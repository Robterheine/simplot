## Monte Carlo Simulation Explorer
## Dependencies: shiny, data.table, ggplot2 (no version constraints)
## No external resources — runs fully offline behind hospital firewalls

options(shiny.maxRequestSize = Inf)

library(shiny)
library(data.table)
library(ggplot2)

# Local helper used in a few places below
`%||%` <- function(a, b) if (is.null(a) || (is.character(a) && !nzchar(a))) b else a

# =====================================================================
# NONMEM-aware file reader
# Strips TABLE NO lines and duplicate headers, then hands to fread.
# =====================================================================
read_nm_file <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[!grepl("^\\s*TABLE\\s+NO", lines, ignore.case = TRUE)]
  lines <- lines[nzchar(trimws(lines))]
  if (length(lines) < 2) return(NULL)
  hdr  <- lines[1]
  body <- lines[-1]
  body <- body[body != hdr]
  tmp  <- tempfile(fileext = ".txt")
  on.exit(unlink(tmp))
  writeLines(c(hdr, body), tmp)
  fread(tmp)
}

# =====================================================================
# Time-profile quantile computation
# =====================================================================
compute_plot_data <- function(dt, x_col, y_col, pis) {
  med <- dt[, .(y = median(get(y_col), na.rm = TRUE)), by = .(x = get(x_col))]
  setnames(med, c("x", "y"), c(x_col, y_col))

  ribbons <- lapply(pis, function(pi) {
    lo_p <- (100 - pi) / 200
    hi_p <- 1 - lo_p
    r <- dt[, .(ymin = quantile(get(y_col), lo_p, na.rm = TRUE),
                ymax = quantile(get(y_col), hi_p, na.rm = TRUE)),
            by = .(x = get(x_col))]
    r[, pi := pi]
    setnames(r, "x", x_col)
    r
  })

  list(median = med, ribbons = ribbons)
}

# =====================================================================
# Boxplot per-group statistics with selectable whisker rule.
# Returns the five-number summary per group plus the outlier rows.
# =====================================================================
compute_box_stats <- function(dt, x_col, y_col, whisker_def) {
  d <- copy(dt)
  d[, .__x := as.character(get(x_col))]
  d[, .__y := as.numeric(get(y_col))]
  d <- d[!is.na(.__y)]

  five <- d[, {
    q   <- quantile(.__y, c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
    iqr <- q[3] - q[1]
    if (whisker_def == "tukey") {
      lo_fence <- q[1] - 1.5 * iqr
      hi_fence <- q[3] + 1.5 * iqr
      inside_lo <- .__y[.__y >= lo_fence]
      inside_hi <- .__y[.__y <= hi_fence]
      lo <- if (length(inside_lo)) min(inside_lo) else min(.__y)
      hi <- if (length(inside_hi)) max(inside_hi) else max(.__y)
    } else if (whisker_def == "minmax") {
      lo <- min(.__y, na.rm = TRUE)
      hi <- max(.__y, na.rm = TRUE)
    } else if (whisker_def == "p5_p95") {
      lo <- quantile(.__y, 0.05, na.rm = TRUE, names = FALSE)
      hi <- quantile(.__y, 0.95, na.rm = TRUE, names = FALSE)
    } else if (whisker_def == "p10_p90") {
      lo <- quantile(.__y, 0.10, na.rm = TRUE, names = FALSE)
      hi <- quantile(.__y, 0.90, na.rm = TRUE, names = FALSE)
    } else {
      lo <- min(.__y, na.rm = TRUE)
      hi <- max(.__y, na.rm = TRUE)
    }
    .(lower = q[1], middle = q[2], upper = q[3],
      ymin = lo, ymax = hi, n = .N)
  }, by = .__x]
  setnames(five, ".__x", x_col)

  # Outliers: rows strictly outside the whisker range of their group
  merged <- merge(d[, .(.__x, .__y)],
                  five[, .(grp_x = get(x_col), ymin, ymax)],
                  by.x = ".__x", by.y = "grp_x", all.x = TRUE)
  outliers <- merged[!is.na(ymin) & (.__y < ymin | .__y > ymax),
                     .(.__x, .__y)]
  setnames(outliers, c(".__x", ".__y"), c(x_col, y_col))

  list(summary = five, outliers = outliers)
}

# =====================================================================
# Apply a list of filter specs (AND-combined).
# Each spec: list(col, num_range = c(lo, hi)) OR list(col, cat_keep = c(...))
# =====================================================================
apply_filters <- function(d, specs) {
  if (is.null(specs) || length(specs) == 0) return(d)
  for (s in specs) {
    if (is.null(s$col) || !nzchar(s$col)) next
    if (!s$col %in% names(d)) next
    col_vec <- d[[s$col]]
    if (is.numeric(col_vec) && !is.null(s$num_range)) {
      if (length(s$num_range) != 2) next
      d <- d[!is.na(col_vec) & col_vec >= s$num_range[1] & col_vec <= s$num_range[2]]
      next
    }
    if (!is.numeric(col_vec) && !is.null(s$cat_keep)) {
      if (length(s$cat_keep) == 0) next
      d <- d[as.character(col_vec) %in% s$cat_keep]
      next
    }
  }
  d
}

# =====================================================================
# Misc helpers
# =====================================================================
parse_pis <- function(txt) {
  vals <- suppressWarnings(as.numeric(trimws(strsplit(txt, ",")[[1]])))
  sort(unique(vals[!is.na(vals) & vals > 0 & vals < 100]))
}

guess_col <- function(nms, patterns, fallback = 1L) {
  for (p in patterns) {
    hit <- grep(p, nms, ignore.case = TRUE, value = TRUE)
    if (length(hit)) return(hit[1])
  }
  nms[min(fallback, length(nms))]
}

# Make a Shiny-safe input ID fragment from an arbitrary string
sanitize_id <- function(s) {
  s <- gsub("[^A-Za-z0-9]", "_", s)
  s <- gsub("_+", "_", s)
  s <- gsub("^_|_$", "", s)
  if (!nzchar(s)) s <- "x"
  s
}

# Build a named vector mapping original group value -> user override.
# Empty/missing override falls back to the original value.
# Returns NULL if labelling is disabled or no labels are set.
build_group_labels <- function(input, x_col, lvls) {
  if (!isTRUE(input$box_labels_enable)) return(NULL)
  if (length(lvls) == 0) return(NULL)
  col_tag <- sanitize_id(x_col)
  any_set <- FALSE
  result <- vapply(lvls, function(v) {
    in_id <- paste0("group_lbl_", col_tag, "_", sanitize_id(v))
    val   <- input[[in_id]]
    if (!is.null(val) && nzchar(val)) {
      any_set <<- TRUE
      val
    } else {
      v
    }
  }, character(1))
  if (!any_set) return(NULL)
  setNames(result, lvls)
}

# Caption text describing what the boxplot shows. English, publication-style.
box_caption <- function(whisker_def, show_outliers, show_jitter, notch) {
  whisk <- switch(whisker_def,
    "tukey"   = "1.5 \u00D7 IQR",
    "minmax"  = "min\u2013max",
    "p5_p95"  = "5th\u201395th percentile",
    "p10_p90" = "10th\u201390th percentile",
    "1.5 \u00D7 IQR"
  )
  parts <- paste0("Box: Q1\u2013Q3 with median line; whiskers: ", whisk, ".")
  if (show_outliers && whisker_def != "minmax") {
    parts <- c(parts, "Points beyond whiskers: outliers.")
  }
  if (show_jitter) {
    parts <- c(parts, "All subjects shown as jittered points.")
  }
  if (notch) {
    parts <- c(parts, "Notches: approximate 95% CI of median.")
  }
  paste(parts, collapse = " ")
}

# =====================================================================
# Colour-blind-friendly palettes
# Categorical: Okabe & Ito (2008), proven safe for the three common
# colour-vision deficiencies. Order: most-distinguishable first.
# Sequential: ramped per Okabe-Ito anchor for monochrome ribbon stacks.
# =====================================================================
okabe_ito <- c(
  "Blue"            = "#0072B2",
  "Vermillion"      = "#D55E00",
  "Bluish green"    = "#009E73",
  "Reddish purple"  = "#CC79A7",
  "Sky blue"        = "#56B4E9",
  "Orange"          = "#E69F00",
  "Yellow"          = "#F0E442",
  "Black"           = "#000000"
)

okabe_ito_light <- c(
  "Blue"            = "#bcd7eb",
  "Vermillion"      = "#f4cdb3",
  "Bluish green"    = "#b3e3d3",
  "Reddish purple"  = "#ecd1de",
  "Sky blue"        = "#cce7f6",
  "Orange"          = "#f7dfb3",
  "Yellow"          = "#fbf6c4",
  "Black"           = "#cccccc"
)

ribbon_schemes <- setNames(
  lapply(names(okabe_ito), function(n) {
    list(light = okabe_ito_light[[n]], dark = okabe_ito[[n]])
  }),
  names(okabe_ito)
)

# =====================================================================
# Publication theme
# =====================================================================
theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size) %+replace%
    theme(
      panel.grid.minor  = element_blank(),
      panel.grid.major  = element_line(colour = "#ececec", size = 0.3),
      panel.border      = element_rect(colour = "#cccccc", fill = NA, size = 0.5),
      axis.title        = element_text(face = "bold", size = base_size),
      axis.text         = element_text(colour = "#333333", size = base_size - 1),
      plot.background   = element_rect(fill = "white", colour = NA),
      legend.background = element_rect(fill = "white", colour = NA),
      legend.key        = element_rect(fill = "white", colour = NA),
      legend.position   = "bottom",
      legend.title      = element_blank(),
      strip.background  = element_rect(fill = "#f0f0f0", colour = "#cccccc"),
      strip.text        = element_text(face = "bold"),
      plot.caption      = element_text(size = base_size - 2, colour = "#555555",
                                       hjust = 0, face = "italic",
                                       margin = margin(t = 8))
    )
}

# =====================================================================
# CSS
# =====================================================================
app_css <- "
html, body {
  overflow-x: hidden;
  font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif;
  color: #2c3e50;
  background: #f7f8fa;
  font-size: 14px;
}

h2 { font-size: 1.4rem; font-weight: 700; color: #1a1a2e; margin-bottom: 2px; }
.subtitle { font-size: 0.82rem; color: #8892a0; margin-bottom: 16px; }

.well {
  background: #fff;
  border: 1px solid #e0e4ea;
  border-radius: 8px;
  box-shadow: 0 1px 4px rgba(0,0,0,0.04);
  padding: 16px 14px;
}

.section-hdr {
  font-size: 0.68rem; font-weight: 700;
  text-transform: uppercase; letter-spacing: 0.07em;
  color: #9ca3af;
  margin: 18px 0 6px; padding-bottom: 4px;
  border-bottom: 1px solid #f0f0f0;
}
.section-hdr:first-child { margin-top: 0; }

.form-control, .shiny-input-container select {
  border: 1px solid #dde1e8; border-radius: 5px;
  font-size: 0.86rem;
  box-sizing: border-box; width: 100%;
}
.form-control:focus {
  border-color: #6b7a8d;
  box-shadow: 0 0 0 2px rgba(107,122,141,0.12);
  outline: none;
}
.control-label { font-size: 0.78rem; font-weight: 600; color: #4a5568; }

.btn-primary {
  background: #2d4a7a; border: none; border-radius: 6px;
  font-weight: 600; font-size: 0.88rem; padding: 9px 20px;
  width: 100%; margin-top: 8px; color: #fff;
}
.btn-primary:hover, .btn-primary:focus { background: #1e3660; color: #fff; }

.btn-default {
  background: #f4f5f7; border: 1px solid #dde1e8;
  border-radius: 5px; font-size: 0.82rem; color: #4a5568;
}

.btn-mini {
  font-size: 0.74rem; padding: 3px 8px; line-height: 1.3;
  background: #f4f5f7; border: 1px solid #dde1e8;
  border-radius: 4px; color: #4a5568;
}
.btn-mini:hover { background: #ebedf0; }

.hint {
  font-size: 0.72rem; color: #9ca3af;
  font-style: italic; margin-top: -2px; margin-bottom: 8px;
}

.ref-line-block, .filter-row {
  border-top: 1px solid #f0f0f0;
  margin-top: 10px;
  padding-top: 8px;
}
.ref-line-block.first, .filter-row.first {
  border-top: none;
  margin-top: 4px;
  padding-top: 0;
}
.ref-line-label, .filter-row-label {
  font-size: 0.72rem; font-weight: 600;
  color: #6b7a8d;
  margin-bottom: 6px;
  letter-spacing: 0.03em;
  display: flex;
  justify-content: space-between;
  align-items: center;
}

.alert-warning {
  background: #fef5e7;
  border: 1px solid #f0c674;
  color: #7a5a1f;
  padding: 10px 14px;
  border-radius: 6px;
  font-size: 0.84rem;
  margin-bottom: 12px;
}

.group-label-row {
  display: flex;
  align-items: center;
  gap: 8px;
  margin-bottom: 4px;
}
.group-label-orig {
  flex: 0 0 30%;
  font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  font-size: 0.78rem;
  color: #6b7a8d;
  text-align: right;
  white-space: nowrap;
  overflow: hidden;
  text-overflow: ellipsis;
}
.group-label-input { flex: 1 1 auto; min-width: 0; }
.group-label-input .form-control {
  font-size: 0.82rem;
  padding: 4px 8px;
  height: auto;
}
.group-label-input .form-group { margin-bottom: 0; }

.nav-tabs { border-bottom: 2px solid #e0e4ea; }
.nav-tabs > li > a {
  font-size: 0.84rem; font-weight: 600; color: #9ca3af;
  border: none; padding: 9px 16px; margin-bottom: -2px;
}
.nav-tabs > li > a:hover { color: #4a5568; background: transparent; border: none; }
.nav-tabs > li.active > a,
.nav-tabs > li.active > a:focus,
.nav-tabs > li.active > a:hover {
  color: #1a1a2e; background: transparent;
  border: none; border-bottom: 2px solid #2d4a7a;
}

.tab-content {
  background: #fff; border: 1px solid #e0e4ea; border-top: none;
  border-radius: 0 0 8px 8px; padding: 16px;
  box-shadow: 0 1px 4px rgba(0,0,0,0.04);
}
"

# =====================================================================
# UI helpers
# =====================================================================
# Reference-line block, prefixed so it can live on multiple tabs
# without input-id collisions. Prefix is one of: 'tp', 'box'.
ref_line_block <- function(prefix, i, default_colour, first = FALSE) {
  tags$div(
    class = paste("ref-line-block", if (first) "first" else ""),
    tags$div(class = "ref-line-label", paste("Line", i)),
    fluidRow(
      column(5, numericInput(paste0(prefix, "_ref_val_", i), "Value", value = NA)),
      column(7, textInput(paste0(prefix, "_ref_lab_", i), "Label",
                          placeholder = if (i == 1) "e.g. IC90" else ""))
    ),
    selectInput(paste0(prefix, "_ref_col_", i), "Colour",
                choices = names(okabe_ito), selected = default_colour)
  )
}

# Draw up to three reference lines onto an existing plot.
# Slot-based staggering: Line 1 right, Line 2 middle, Line 3 left.
# White-backed labels stay readable over any background.
draw_ref_lines <- function(p, input, prefix, x_range, log_y,
                           categorical_x = FALSE, n_groups = NULL) {
  if (categorical_x && !is.null(n_groups) && n_groups > 0) {
    x_range <- c(0.5, n_groups + 0.5)
  }
  stagger    <- !is.null(x_range) && all(is.finite(x_range)) && diff(x_range) > 0
  x_span     <- if (stagger) diff(x_range) else 1
  slot_fracs <- c(0.98, 0.65, 0.32)

  for (i in 1:3) {
    val <- input[[paste0(prefix, "_ref_val_", i)]]
    if (is.null(val) || is.na(val)) next
    if (isTRUE(log_y) && val <= 0) next
    lab      <- input[[paste0(prefix, "_ref_lab_", i)]]
    col_name <- input[[paste0(prefix, "_ref_col_", i)]]
    line_col <- if (!is.null(col_name) && col_name %in% names(okabe_ito))
                  okabe_ito[[col_name]] else "#333333"
    p <- p + geom_hline(yintercept = val, colour = line_col,
                        linetype = "dashed", size = 0.6)
    if (!is.null(lab) && nzchar(lab)) {
      if (stagger) {
        x_pos <- x_range[1] + slot_fracs[i] * x_span
        hj    <- 1
      } else {
        x_pos <- Inf
        hj    <- 1.05
      }
      p <- p + annotate("label", x = x_pos, y = val, label = lab,
                        hjust = hj, vjust = 0.5,
                        colour = line_col, fill = "white",
                        size = 3.3, fontface = "italic")
    }
  }
  p
}

# =====================================================================
# UI
# =====================================================================
ui <- fluidPage(
  tags$head(tags$style(HTML(app_css))),

  titlePanel(tagList(
    tags$h2("Monte Carlo Simulation Explorer"),
    tags$div(class = "subtitle",
             "Prediction intervals, boxplots, and observed data overlay")
  ), windowTitle = "MC Sim Explorer"),

  sidebarLayout(
    sidebarPanel(width = 3,

      tags$div(class = "section-hdr", "Simulation file"),
      fileInput("file_sim", NULL,
                accept  = c(".csv", ".tab", ".txt", ".dat", ".tsv"),
                placeholder = "sdtab / simtab / csv",
                buttonLabel = "Browse"),
      uiOutput("ui_id_col"),

      # ---- Time-profile-specific controls ----
      conditionalPanel(
        condition = "input.tabs == 'Time profile'",
        tags$div(class = "section-hdr", "Time-profile axes"),
        uiOutput("ui_tp_x_col"),
        uiOutput("ui_tp_y_col"),
        textInput("tp_x_label", "X-axis label", placeholder = "e.g. Time (h)"),
        textInput("tp_y_label", "Y-axis label",
                  placeholder = "e.g. Concentration (mg/L)"),
        checkboxInput("tp_log_y", "Log Y-axis", FALSE),

        tags$div(class = "section-hdr", "Prediction intervals"),
        textInput("pi_levels", NULL, value = "90, 95",
                  placeholder = "e.g. 80, 90, 95"),
        tags$div(class = "hint", "Comma-separated percentages."),

        tags$div(class = "section-hdr", "Reference lines"),
        checkboxInput("tp_ref_enable", "Show reference lines", value = FALSE),
        conditionalPanel(
          condition = "input.tp_ref_enable == true",
          ref_line_block("tp", 1, default_colour = "Black",        first = TRUE),
          ref_line_block("tp", 2, default_colour = "Vermillion"),
          ref_line_block("tp", 3, default_colour = "Bluish green")
        ),

        tags$div(class = "section-hdr", "Colours"),
        selectInput("tp_col_scheme", "Simulation bands",
                    names(ribbon_schemes), selected = "Blue"),
        selectInput("tp_col_obs", "Observed points",
                    names(okabe_ito), selected = "Vermillion"),

        tags$div(class = "section-hdr", "Observed data (optional)"),
        fileInput("file_obs", NULL,
                  accept  = c(".csv", ".tab", ".txt", ".dat", ".tsv"),
                  placeholder = "Observed dataset",
                  buttonLabel = "Browse"),
        uiOutput("ui_obs_x"),
        uiOutput("ui_obs_y"),
        uiOutput("ui_obs_filter_match")
      ),

      # ---- Boxplot-specific controls ----
      conditionalPanel(
        condition = "input.tabs == 'Boxplot'",
        tags$div(class = "section-hdr", "Boxplot axes"),
        uiOutput("ui_box_x_col"),
        uiOutput("ui_box_y_col"),
        textInput("box_x_label", "X-axis label", placeholder = "e.g. Dose group"),
        textInput("box_y_label", "Y-axis label",
                  placeholder = "e.g. Trough (mg/L)"),
        checkboxInput("box_log_y", "Log Y-axis", FALSE),

        tags$div(class = "section-hdr", "Group labels"),
        checkboxInput("box_labels_enable",
                      "Customise group tick labels", value = FALSE),
        conditionalPanel(
          condition = "input.box_labels_enable == true",
          tags$div(class = "hint",
                   "Leave a field blank to keep the original value."),
          uiOutput("ui_box_group_labels"),
          actionButton("btn_reset_labels", "Clear all overrides",
                       class = "btn-mini", style = "margin-top: 6px;")
        ),

        tags$div(class = "section-hdr", "Boxplot style"),
        selectInput("box_whisker", "Whisker definition",
                    choices = c("Tukey (1.5 \u00D7 IQR)" = "tukey",
                                "Min\u2013max (no outliers)" = "minmax",
                                "5th\u201395th percentile" = "p5_p95",
                                "10th\u201390th percentile" = "p10_p90"),
                    selected = "tukey"),
        checkboxInput("box_outliers", "Show outliers as points", value = TRUE),
        checkboxInput("box_jitter",   "Overlay all subjects (jitter)", value = FALSE),
        checkboxInput("box_notch",    "Notched boxes (\u224895% CI of median)",
                      value = FALSE),
        sliderInput("box_width", "Box width", min = 0.2, max = 1.0,
                    value = 0.6, step = 0.1, ticks = FALSE),

        tags$div(class = "section-hdr", "Reference lines"),
        checkboxInput("box_ref_enable", "Show reference lines", value = FALSE),
        conditionalPanel(
          condition = "input.box_ref_enable == true",
          ref_line_block("box", 1, default_colour = "Black",        first = TRUE),
          ref_line_block("box", 2, default_colour = "Vermillion"),
          ref_line_block("box", 3, default_colour = "Bluish green")
        ),

        tags$div(class = "section-hdr", "Colours"),
        tags$div(class = "hint",
                 "Group fills use Okabe\u2013Ito (colour-blind safe). ",
                 "Up to 8 groups distinct; beyond that, colours cycle.")
      ),

      # ---- Shared filters (apply to all plots) ----
      tags$div(class = "section-hdr", "Filters"),
      tags$div(class = "hint",
               "Filters apply to all plots (AND-combined). ",
               "Empty selections are ignored."),
      uiOutput("ui_filter_rows"),
      actionButton("btn_add_filter", "+ Add filter", class = "btn-mini",
                   style = "margin-top: 4px;"),

      tags$hr(),
      actionButton("btn_plot", "Generate Plot", class = "btn-primary")
    ),

    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Time profile",
          uiOutput("tp_warnings"),
          plotOutput("tp_plot", height = "560px"),
          tags$hr(),
          tags$div(class = "section-hdr", "Export"),
          fluidRow(
            column(3, selectInput("tp_exp_fmt", "Format",
                     c("PDF" = "pdf", "PNG" = "png", "TIFF" = "tiff"),
                     selected = "pdf")),
            column(2, numericInput("tp_exp_w", "Width (in)",
                     6.5, min = 1, max = 20, step = 0.5)),
            column(2, numericInput("tp_exp_h", "Height (in)",
                     4, min = 1, max = 20, step = 0.5)),
            column(2, numericInput("tp_exp_dpi", "DPI",
                     300, min = 72, max = 1200, step = 50)),
            column(3, downloadButton("btn_tp_download", "Download",
                     class = "btn-primary",
                     style = "margin-top:25px; width:100%;"))
          )
        ),
        tabPanel("Boxplot",
          uiOutput("box_warnings"),
          plotOutput("box_plot", height = "560px"),
          tags$hr(),
          tags$div(class = "section-hdr", "Export"),
          fluidRow(
            column(3, selectInput("box_exp_fmt", "Format",
                     c("PDF" = "pdf", "PNG" = "png", "TIFF" = "tiff"),
                     selected = "pdf")),
            column(2, numericInput("box_exp_w", "Width (in)",
                     6.5, min = 1, max = 20, step = 0.5)),
            column(2, numericInput("box_exp_h", "Height (in)",
                     4, min = 1, max = 20, step = 0.5)),
            column(2, numericInput("box_exp_dpi", "DPI",
                     300, min = 72, max = 1200, step = 50)),
            column(3, downloadButton("btn_box_download", "Download",
                     class = "btn-primary",
                     style = "margin-top:25px; width:100%;"))
          )
        ),
        tabPanel("Data preview",
          tags$br(),
          verbatimTextOutput("data_summary"),
          tags$br(),
          tableOutput("data_head")
        )
      )
    )
  )
)

# =====================================================================
# SERVER
# =====================================================================
server <- function(input, output, session) {

  # ---- Reactive data ----
  sim <- reactive({
    req(input$file_sim)
    read_nm_file(input$file_sim$datapath)
  })

  obs <- reactive({
    req(input$file_obs)
    read_nm_file(input$file_obs$datapath)
  })

  # ---- Shared subject ID column selector ----
  output$ui_id_col <- renderUI({
    req(sim())
    nms <- names(sim())
    sel <- guess_col(nms, c("^ID$", "USUBJID", "SUBJID", "SUBJ"))
    selectInput("id_col", "Subject ID column", nms, selected = sel)
  })

  # ---- Time-profile column selectors ----
  output$ui_tp_x_col <- renderUI({
    req(sim())
    nms <- names(sim())
    sel <- guess_col(nms, c("^TIME$", "TIMEDAYS", "^TAD$", "^TSLD$"), 2L)
    selectInput("tp_x_col", "Independent variable (X)", nms, selected = sel)
  })

  output$ui_tp_y_col <- renderUI({
    req(sim())
    nms <- names(sim())
    sel <- guess_col(nms, c("^IPRED$", "^DV$", "^PRED$", "^CONC$", "^Y$"), 3L)
    selectInput("tp_y_col", "Dependent variable (Y)", nms, selected = sel)
  })

  output$ui_obs_x <- renderUI({
    req(obs())
    nms <- names(obs())
    sel <- guess_col(nms, c("^TIME$", "TIMEDAYS", "^TAD$"), 1L)
    selectInput("obs_x", "Observed X variable", nms, selected = sel)
  })

  output$ui_obs_y <- renderUI({
    req(obs())
    nms <- names(obs())
    sel <- guess_col(nms, c("^DV$", "^CONC$", "^Y$", "^IPRED$"), 2L)
    selectInput("obs_y", "Observed Y variable", nms, selected = sel)
  })

  output$ui_obs_filter_match <- renderUI({
    if (is.null(input$file_obs)) return(NULL)
    specs <- filter_specs()
    cols  <- vapply(specs, function(s) s$col %||% "", character(1))
    cols  <- cols[nzchar(cols)]
    if (length(cols) == 0) return(NULL)
    obs_nms <- names(obs())
    matched <- intersect(cols, obs_nms)
    if (length(matched) == 0) return(NULL)
    checkboxInput("apply_filters_to_obs",
                  paste0("Also apply matching filters to observed data (",
                         paste(matched, collapse = ", "), ")"),
                  value = FALSE)
  })

  # ---- Boxplot column selectors ----
  output$ui_box_x_col <- renderUI({
    req(sim())
    nms <- names(sim())
    sel <- guess_col(nms, c("^GROUP$", "^ARM$", "^COHORT$",
                            "^DOSEGRP$", "^DOSE$"), 1L)
    tagList(
      selectInput("box_x_col", "Group variable (X)", nms, selected = sel),
      checkboxInput("box_x_force_cat",
                    "Treat X as categorical (recommended for coded groups)",
                    value = TRUE)
    )
  })

  output$ui_box_y_col <- renderUI({
    req(sim())
    nms <- names(sim())
    sel <- guess_col(nms, c("^CMIN$", "^CTROUGH$", "^CMAX$", "^AUC$",
                            "^IPRED$", "^DV$", "^Y$"), 2L)
    selectInput("box_y_col", "Outcome (Y, continuous)", nms, selected = sel)
  })

  # ---- Group labels for the boxplot X axis ----
  # Built from the UNFILTERED sim() so that filter changes don't reset the
  # inputs. Input IDs include the column name + sanitized value, so swapping
  # the X column gives a fresh set of IDs and prior labels don't bleed over.
  box_group_levels <- reactive({
    req(sim(), input$box_x_col)
    d <- sim()
    if (!input$box_x_col %in% names(d)) return(character(0))
    col <- d[[input$box_x_col]]
    is_categorical <- isTRUE(input$box_x_force_cat) || !is.numeric(col)
    if (!is_categorical) return(character(0))
    if (is.numeric(col)) {
      as.character(sort(unique(col[!is.na(col)])))
    } else {
      sort(unique(as.character(col[!is.na(col)])))
    }
  })

  output$ui_box_group_labels <- renderUI({
    req(input$box_x_col)
    lvls <- box_group_levels()
    if (length(lvls) == 0) {
      return(tags$div(class = "hint",
        "Custom labels are only available when X is categorical."))
    }
    if (length(lvls) > 30) {
      return(tags$div(class = "hint",
        paste0("Too many groups (", length(lvls),
               ") for label customisation.")))
    }
    col_tag <- sanitize_id(input$box_x_col)
    rows <- lapply(lvls, function(v) {
      in_id <- paste0("group_lbl_", col_tag, "_", sanitize_id(v))
      tags$div(class = "group-label-row",
        tags$div(class = "group-label-orig", title = v, v),
        tags$div(class = "group-label-input",
                 textInput(in_id, NULL, value = "", placeholder = v))
      )
    })
    do.call(tagList, rows)
  })

  observeEvent(input$btn_reset_labels, {
    lvls <- box_group_levels()
    if (length(lvls) == 0) return()
    col_tag <- sanitize_id(input$box_x_col)
    for (v in lvls) {
      in_id <- paste0("group_lbl_", col_tag, "_", sanitize_id(v))
      updateTextInput(session, in_id, value = "")
    }
  })

  # ====================================================================
  # MULTIPLE FILTERS — dynamic rows with add/remove
  # IDs are monotone (never reused) so observers don't cross-fire.
  # ====================================================================
  rv <- reactiveValues(
    filter_ids = integer(0),
    counter    = 0L
  )

  observeEvent(input$btn_add_filter, {
    rv$counter    <- rv$counter + 1L
    rv$filter_ids <- c(rv$filter_ids, rv$counter)
  })

  # Wire remove buttons for each row. once=TRUE makes the observer
  # self-destruct after firing, avoiding leaks across renders.
  observe({
    ids <- rv$filter_ids
    lapply(ids, function(id) {
      local({
        this_id  <- id
        btn_name <- paste0("rm_filter_", this_id)
        observeEvent(input[[btn_name]], {
          rv$filter_ids <- setdiff(rv$filter_ids, this_id)
        }, ignoreInit = TRUE, once = TRUE)
      })
    })
    invisible(NULL)
  })

  output$ui_filter_rows <- renderUI({
    req(sim())
    nms <- names(sim())
    if (length(rv$filter_ids) == 0) {
      return(tags$div(class = "hint",
                      "No filters. Click \u201C+ Add filter\u201D to add one."))
    }
    rows <- lapply(seq_along(rv$filter_ids), function(k) {
      id    <- rv$filter_ids[k]
      first <- k == 1
      tags$div(
        class = paste("filter-row", if (first) "first" else ""),
        tags$div(class = "filter-row-label",
                 tagList(
                   tags$span(paste("Filter", k)),
                   actionButton(paste0("rm_filter_", id), "remove",
                                class = "btn-mini")
                 )),
        selectInput(paste0("flt_col_", id), "Column",
                    choices = c("(select column)" = "", nms)),
        uiOutput(paste0("flt_widget_", id))
      )
    })
    do.call(tagList, rows)
  })

  # Render the per-row widget (slider or multi-select) based on column type.
  # We register a renderUI for every active id on each invalidation.
  observe({
    req(sim())
    d <- sim()
    for (id in rv$filter_ids) {
      local({
        this_id  <- id
        col_input_name <- paste0("flt_col_", this_id)
        widget_o <- paste0("flt_widget_", this_id)

        output[[widget_o]] <- renderUI({
          col_in <- input[[col_input_name]]
          if (is.null(col_in) || !nzchar(col_in)) return(NULL)
          if (!col_in %in% names(d)) return(NULL)
          column_vec <- d[[col_in]]
          if (is.numeric(column_vec)) {
            rng <- suppressWarnings(range(column_vec, na.rm = TRUE))
            if (!all(is.finite(rng))) {
              return(tags$div(class = "hint",
                              "No usable values in this column."))
            }
            if (rng[1] == rng[2]) {
              return(tags$div(class = "hint",
                              paste0("Single value: ", rng[1], ".")))
            }
            step <- signif((rng[2] - rng[1]) / 100, 2)
            sliderInput(paste0("flt_num_", this_id), "Range",
                        min = rng[1], max = rng[2],
                        value = rng, step = step)
          } else {
            lvls <- sort(unique(as.character(column_vec[!is.na(column_vec)])))
            if (length(lvls) == 0) {
              return(tags$div(class = "hint",
                              "No usable values in this column."))
            }
            selectizeInput(paste0("flt_cat_", this_id), "Keep values",
                           choices = lvls, selected = lvls, multiple = TRUE,
                           options = list(plugins = list("remove_button")))
          }
        })
      })
    }
  })

  # Gather active filter specs as a list
  filter_specs <- reactive({
    lapply(rv$filter_ids, function(id) {
      list(
        col       = input[[paste0("flt_col_", id)]],
        num_range = input[[paste0("flt_num_", id)]],
        cat_keep  = input[[paste0("flt_cat_", id)]]
      )
    })
  })

  # ====================================================================
  # Filtered datasets
  # ====================================================================
  filtered_sim <- reactive({
    apply_filters(sim(), filter_specs())
  })

  filtered_obs <- reactive({
    if (is.null(input$file_obs)) return(NULL)
    d <- obs()
    if (isTRUE(input$apply_filters_to_obs)) {
      specs <- Filter(function(s) !is.null(s$col) && nzchar(s$col) &&
                                  s$col %in% names(d),
                      filter_specs())
      d <- apply_filters(d, specs)
    }
    d
  })

  # Axis labels with fallback to column name
  tp_x_lab <- reactive({
    if (!is.null(input$tp_x_label) && nzchar(input$tp_x_label))
      input$tp_x_label else input$tp_x_col
  })
  tp_y_lab <- reactive({
    if (!is.null(input$tp_y_label) && nzchar(input$tp_y_label))
      input$tp_y_label else input$tp_y_col
  })
  box_x_lab <- reactive({
    if (!is.null(input$box_x_label) && nzchar(input$box_x_label))
      input$box_x_label else input$box_x_col
  })
  box_y_lab <- reactive({
    if (!is.null(input$box_y_label) && nzchar(input$box_y_label))
      input$box_y_label else input$box_y_col
  })

  # ====================================================================
  # TIME PROFILE PLOT
  # ====================================================================
  the_tp_plot <- eventReactive(input$btn_plot, {
    req(sim(), input$tp_x_col, input$tp_y_col)
    sim_d <- filtered_sim()
    validate(need(nrow(sim_d) > 0,
                  "Filters removed all simulation rows. Loosen them."))

    pis <- parse_pis(input$pi_levels)
    pd  <- compute_plot_data(sim_d, input$tp_x_col, input$tp_y_col, pis)

    n_pi   <- length(pis)
    scheme <- ribbon_schemes[[input$tp_col_scheme]]
    fills  <- if (n_pi > 0) colorRampPalette(c(scheme$light, scheme$dark))(n_pi)
              else character(0)

    p <- ggplot()

    if (n_pi > 0) {
      pi_lvls    <- paste0(sort(pis, decreasing = TRUE), "% PI")
      ribbons_dt <- rbindlist(pd$ribbons)
      ribbons_dt[, pi_lbl := factor(paste0(pi, "% PI"), levels = pi_lvls)]
      p <- p + geom_ribbon(
        data = ribbons_dt,
        aes_string(x = input$tp_x_col, ymin = "ymin", ymax = "ymax",
                   fill = "pi_lbl"),
        alpha = 0.50
      ) + scale_fill_manual(values = setNames(fills, pi_lvls))
    }

    p <- p + geom_line(
      data = pd$median,
      aes_string(x = input$tp_x_col, y = input$tp_y_col),
      colour = scheme$dark, size = 1.0
    )

    if (!is.null(input$file_obs) &&
        !is.null(input$obs_x) && !is.null(input$obs_y)) {
      obs_d   <- filtered_obs()
      obs_col <- okabe_ito[[input$tp_col_obs]]
      p <- p + geom_point(
        data  = obs_d,
        aes_string(x = input$obs_x, y = input$obs_y),
        colour = obs_col, alpha = 0.5, size = 1.6
      )
    }

    if (isTRUE(input$tp_log_y)) p <- p + scale_y_log10()

    if (isTRUE(input$tp_ref_enable)) {
      x_range <- suppressWarnings(range(sim_d[[input$tp_x_col]], na.rm = TRUE))
      p <- draw_ref_lines(p, input, "tp", x_range, input$tp_log_y)
    }

    p + labs(x = tp_x_lab(), y = tp_y_lab()) + theme_pub()
  })

  output$tp_plot <- renderPlot({ the_tp_plot() })

  output$tp_warnings <- renderUI({
    if (is.null(input$file_sim)) {
      return(tags$div(class = "alert-warning",
                      "Upload a simulation file to begin."))
    }
    NULL
  })

  output$btn_tp_download <- downloadHandler(
    filename = function() paste0("time_profile.", input$tp_exp_fmt),
    content  = function(file) {
      ggsave(file, plot = the_tp_plot(),
             device = input$tp_exp_fmt,
             width  = input$tp_exp_w,
             height = input$tp_exp_h,
             dpi    = input$tp_exp_dpi,
             units  = "in")
    }
  )

  # ====================================================================
  # BOXPLOT — input validation + plot
  # ====================================================================
  # We require exactly one Y value per (subject, group). If not, show
  # a warning explaining what's wrong and how to fix it.
  box_validation <- reactive({
    req(input$file_sim, input$id_col, input$box_x_col, input$box_y_col)
    d  <- filtered_sim()
    if (nrow(d) == 0) {
      return(list(ok = FALSE,
                  msg = "Filters removed all simulation rows."))
    }
    id <- input$id_col
    xc <- input$box_x_col
    yc <- input$box_y_col
    if (!all(c(id, xc, yc) %in% names(d))) {
      return(list(ok = FALSE,
                  msg = "Selected columns not found in data."))
    }
    counts <- d[, .N, by = c(id, xc)]
    multi  <- counts[N > 1]
    if (nrow(multi) > 0) {
      n_problem <- nrow(multi)
      example   <- multi[1]
      return(list(
        ok = FALSE,
        msg = paste0(
          "Found ", n_problem,
          " (subject, group) combination(s) with more than one row. ",
          "A boxplot requires exactly one Y value per subject per group. ",
          "Example: subject ", example[[id]], " in group ", example[[xc]],
          " has ", example$N, " rows. ",
          "Fix by choosing a different Subject ID column, ",
          "or by adding filters that narrow to one row per subject per group."
        )
      ))
    }
    n_groups <- length(unique(d[[xc]]))
    if (n_groups > 30) {
      return(list(
        ok = FALSE,
        msg = paste0("Group column has ", n_groups,
                     " unique values. That's too many for a readable boxplot. ",
                     "Choose a coarser grouping variable or filter the data.")
      ))
    }
    list(ok = TRUE, msg = NULL, n_groups = n_groups)
  })

  output$box_warnings <- renderUI({
    if (is.null(input$file_sim)) {
      return(tags$div(class = "alert-warning",
                      "Upload a simulation file to begin."))
    }
    v <- tryCatch(box_validation(), error = function(e) NULL)
    if (is.null(v) || isTRUE(v$ok)) return(NULL)
    tags$div(class = "alert-warning", v$msg)
  })

  the_box_plot <- eventReactive(input$btn_plot, {
    v <- box_validation()
    validate(need(isTRUE(v$ok), v$msg))

    d  <- copy(filtered_sim())
    xc <- input$box_x_col
    yc <- input$box_y_col

    # Coerce X to factor if requested or if non-numeric
    if (isTRUE(input$box_x_force_cat) || !is.numeric(d[[xc]])) {
      if (is.numeric(d[[xc]])) {
        # Sort numerically, then convert to character for factor levels
        lvls <- as.character(sort(unique(d[[xc]])))
      } else {
        lvls <- sort(unique(as.character(d[[xc]])))
      }
      d[[xc]] <- factor(as.character(d[[xc]]), levels = lvls)
    }

    stats <- compute_box_stats(d, xc, yc, input$box_whisker)
    summ  <- stats$summary
    outs  <- stats$outliers

    # Preserve factor order
    if (is.factor(d[[xc]])) {
      summ[[xc]] <- factor(summ[[xc]], levels = levels(d[[xc]]))
      if (nrow(outs) > 0) {
        outs[[xc]] <- factor(outs[[xc]], levels = levels(d[[xc]]))
      }
    }

    # Cycle Okabe-Ito over group levels
    grp_levels <- if (is.factor(summ[[xc]])) levels(summ[[xc]])
                  else as.character(sort(unique(summ[[xc]])))
    n_grp    <- length(grp_levels)
    pal      <- rep(unname(okabe_ito), length.out = n_grp)
    fill_map <- setNames(pal, grp_levels)

    p <- ggplot() +
      geom_boxplot(
        data  = summ,
        aes_string(x = xc, ymin = "ymin", lower = "lower",
                   middle = "middle", upper = "upper", ymax = "ymax",
                   fill = xc),
        stat   = "identity",
        width  = input$box_width,
        notch  = isTRUE(input$box_notch),
        colour = "#2c3e50",
        size   = 0.4,
        alpha  = 0.85
      ) +
      scale_fill_manual(values = fill_map, guide = "none")

    if (isTRUE(input$box_outliers) && input$box_whisker != "minmax" &&
        nrow(outs) > 0) {
      p <- p + geom_point(
        data   = outs,
        aes_string(x = xc, y = yc),
        shape  = 21, size = 1.8, stroke = 0.4,
        colour = "#2c3e50", fill = "white", alpha = 0.85
      )
    }

    if (isTRUE(input$box_jitter)) {
      p <- p + geom_jitter(
        data   = d,
        aes_string(x = xc, y = yc),
        width  = 0.12, height = 0,
        size   = 1.1, alpha = 0.35, colour = "#2c3e50"
      )
    }

    if (isTRUE(input$box_log_y)) p <- p + scale_y_log10()

    # Apply custom group labels to the X axis (tick labels only;
    # factor levels and fill mapping are untouched)
    labels_map <- build_group_labels(input, xc, grp_levels)
    if (!is.null(labels_map)) {
      p <- p + scale_x_discrete(labels = labels_map)
    }

    if (isTRUE(input$box_ref_enable)) {
      p <- draw_ref_lines(p, input, "box",
                          x_range = NULL, log_y = input$box_log_y,
                          categorical_x = TRUE, n_groups = n_grp)
    }

    cap <- box_caption(input$box_whisker, input$box_outliers,
                       input$box_jitter, input$box_notch)

    p + labs(x = box_x_lab(), y = box_y_lab(), caption = cap) + theme_pub()
  })

  output$box_plot <- renderPlot({ the_box_plot() })

  output$btn_box_download <- downloadHandler(
    filename = function() paste0("boxplot.", input$box_exp_fmt),
    content  = function(file) {
      ggsave(file, plot = the_box_plot(),
             device = input$box_exp_fmt,
             width  = input$box_exp_w,
             height = input$box_exp_h,
             dpi    = input$box_exp_dpi,
             units  = "in")
    }
  )

  # ====================================================================
  # DATA PREVIEW
  # ====================================================================
  output$data_summary <- renderPrint({
    req(sim())
    d  <- sim()
    fd <- filtered_sim()
    cat("Rows (raw):", nrow(d), "  Columns:", ncol(d), "\n")
    cat("Rows after filters:", nrow(fd), "\n")
    cat("Active filters:", length(filter_specs()), "\n")
    cat("Columns:", paste(names(d), collapse = ", "), "\n")
    if (!is.null(input$id_col) && input$id_col %in% names(d)) {
      cat("Unique subjects (raw):", length(unique(d[[input$id_col]])), "\n")
      cat("Unique subjects (filtered):",
          length(unique(fd[[input$id_col]])), "\n")
    }
  })

  output$data_head <- renderTable({
    req(sim())
    head(filtered_sim(), 30)
  }, digits = 4, striped = TRUE, hover = TRUE, bordered = TRUE)
}

shinyApp(ui, server)
