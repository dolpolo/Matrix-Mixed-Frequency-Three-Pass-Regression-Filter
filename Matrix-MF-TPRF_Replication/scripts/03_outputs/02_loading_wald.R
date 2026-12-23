# Publish the loading-structure figure and the baseline row-Wald table.
# Scientific simulations/results retain their own separate scripts.
if (!file.exists("config/settings.R")) stop("Run from project root")

# Use --wald-only to regenerate only the table from saved empirical results.
wald_only <- "--wald-only" %in% commandArgs(trailingOnly = TRUE)
if (!wald_only) {
  # Regenerate the seeded monthly diagnostic, never reuse the old MF or PCA figure.
  source("scripts/02_monte_carlo/02_loading_maps.R",
         local = new.env(parent = globalenv()))
}

tab_dir <- "results/paper/main/tables"
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# Combine the existing scalar-target joint and individual Wald results.
# Keep the original table filename and LaTeX label for the main paper.
wald_dir <- "results/empirical/matrix/tables"
src <- file.path(wald_dir, "row_wald_scalar_fixed50_fixed.tex")
joint_src <- file.path(wald_dir, "row_wald_joint_scalar_fixed50_fixed.csv")
individual_src <- file.path(wald_dir, "row_wald_scalar_fixed50_fixed.csv")
dst <- file.path(tab_dir, "table_row_wald_single_restrictions.tex")

if (all(file.exists(c(src, joint_src, individual_src)))) {
  joint <- utils::read.csv(joint_src, stringsAsFactors = FALSE)
  if (nrow(joint) != 1L ||
      !all(c("wald", "df", "p_value") %in% names(joint)) ||
      any(!is.finite(c(joint$wald, joint$df, joint$p_value))) ||
      joint$df != 7 || joint$wald < 0 ||
      joint$p_value < 0 || joint$p_value > 1) {
    stop("Invalid scalar-target joint Wald results: ", joint_src)
  }

  # Display the joint p-value in scientific notation when appropriate.
  show_joint_p <- function(p) {
    if (p == 0) return("$0$")
    if (p >= 1e-4) return(sprintf("%.4f", p))
    parts <- strsplit(sprintf("%.2e", p), "e", fixed = TRUE)[[1L]]
    sprintf("$%s\\times 10^{%d}$", parts[1L], as.integer(parts[2L]))
  }

  # Retain the original individual-test values, precision and table notes.
  tab <- readLines(src, warn = FALSE)
  top <- which(trimws(tab) == "\\toprule")
  mid <- which(trimws(tab) == "\\midrule")
  bottom <- which(trimws(tab) == "\\bottomrule")
  note <- which(startsWith(tab, "\\footnotesize \\emph{Notes:}"))
  note_end <- which(trimws(tab) == "\\end{minipage}")
  tab_start <- which(trimws(tab) == "\\begin{tabular}{lrrrrr}")
  if (any(lengths(list(top, mid, bottom, note, note_end, tab_start)) != 1L) ||
      !(tab_start < top && top < mid && mid < bottom && bottom < note && note < note_end)) {
    stop("Unexpected individual Wald table format: ", src)
  }

  # Use the unrounded adjusted p-values to highlight significant results.
  individual <- utils::read.csv(individual_src, stringsAsFactors = FALSE)
  if (!all(c("country", "p_bonferroni") %in% names(individual)) ||
      nrow(individual) != 8L || anyDuplicated(individual$country) ||
      any(!is.finite(individual$p_bonferroni)) ||
      any(individual$p_bonferroni < 0 | individual$p_bonferroni > 1)) {
    stop("Invalid individual Wald results: ", individual_src)
  }
  row_end <- " \\\\"
  individual_rows <- tab[seq.int(mid + 1L, bottom - 1L)]
  seen <- character(0)
  individual_rows <- vapply(individual_rows, function(line) {
    line <- trimws(line)
    if (!endsWith(line, row_end)) stop("Unexpected Wald row: ", line)
    cells <- trimws(strsplit(substr(line, 1L, nchar(line) - nchar(row_end)),
                              "&", fixed = TRUE)[[1L]])
    if (length(cells) != 6L) stop("Unexpected Wald row: ", line)
    i <- match(cells[1L], individual$country)
    if (is.na(i)) stop("Country missing from individual Wald CSV: ", cells[1L])
    seen <<- c(seen, cells[1L])
    if (individual$p_bonferroni[i] < 0.05) {
      cells[6L] <- paste0("\\textbf{", cells[6L], "}")
      # Bold math-mode p-values as well as ordinary numeric p-values.
      if (startsWith(cells[6L], "\\textbf{$")) {
        cells[6L] <- paste0("{\\boldmath ", cells[6L], "}")
      }
    }
    paste0(paste(cells, collapse = " & "), row_end)
  }, character(1L), USE.NAMES = FALSE)
  if (length(seen) != nrow(individual) || !setequal(seen, individual$country)) {
    stop("Individual Wald CSV and LaTeX rows do not match.")
  }

  joint_row <- function(label, value) paste0(label, " & ", value, row_end)
  panel_a <- c(
    "\\begin{minipage}[t]{0.29\\linewidth}",
    "\\centering",
    "\\begin{tabular}[t]{@{}lr@{}}",
    "\\toprule",
    paste0("\\multicolumn{2}{@{}l}{\\textit{Panel A: Joint test}}", row_end),
    "\\midrule",
    joint_row("Statistic", "Value"),
    "\\midrule",
    joint_row("Wald", sprintf("%.3f", joint$wald)),
    joint_row("df", as.character(joint$df)),
    joint_row("$p$-value", show_joint_p(joint$p_value)),
    joint_row("Decision", if (joint$p_value < 0.05) "Reject" else "Do not reject"),
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{minipage}%",
    "\\hfill%"
  )
  panel_b <- c(
    "\\begin{minipage}[t]{0.68\\linewidth}",
    "\\centering",
    "\\begin{tabular}[t]{@{}lrrrrr@{}}",
    "\\toprule",
    paste0("\\multicolumn{6}{@{}l}{\\textit{Panel B: Individual tests}}", row_end),
    "\\midrule",
    paste0("Country & $\\widehat R_i^{(1)}$ & SE & Wald & $p$-value & Bonf. $p$-value", row_end),
    "\\midrule",
    individual_rows,
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{minipage}",
    "\\par"
  )

  note_prefix <- "\\footnotesize \\emph{Notes:}"
  notes <- tab[seq.int(note, note_end - 1L)]
  notes[1L] <- paste0(
    note_prefix,
    " Panel A tests equality of all eight predictive row loadings ",
    "using seven restrictions (Germany as reference). Panel B:",
    substring(notes[1L], nchar(note_prefix) + 1L)
  )
  notes <- c(notes, "SE denotes standard error. Bold adjusted $p$-values indicate rejection at 5\\%.")

  # One table, one caption and label, and one shared note below both panels.
  out <- c(tab[seq_len(tab_start - 1L)],
           "\\setlength{\\tabcolsep}{3pt}",
           panel_a, panel_b,
           "\\vspace{0.12cm}",
           "\\begin{minipage}{0.96\\textwidth}",
           notes, "\\end{minipage}", "\\end{table}")
  writeLines(out, dst, useBytes = TRUE)
  message("Published joint and individual Wald tests: ", dst)
  print(joint, row.names = FALSE)
} else {
  required <- c(src, joint_src, individual_src)
  missing <- required[!file.exists(required)]
  msg <- paste("Wald table unavailable. Missing saved results:",
               paste(missing, collapse = "; "))
  if (wald_only || length(missing) < length(required)) stop(msg)
  message(msg)
}
