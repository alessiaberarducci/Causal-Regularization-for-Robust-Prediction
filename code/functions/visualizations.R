# Plots of coefficient paths, prediction risks, and causal graphs.

plot_bias_variance_path <- function(
    decomposition, gamma_grid, file = NULL, x_max = max(gamma_grid),
    log_x = TRUE, best_gamma = NULL) {
  required <- c("squared_bias", "variance")
  if (!all(required %in% names(decomposition))) {
    stop("decomposition must contain squared_bias and variance.")
  }
  if (any(vapply(decomposition[required], length, integer(1L)) !=
          length(gamma_grid))) {
    stop("All decomposition curves must match gamma_grid.")
  }

  gamma_order <- order(gamma_grid)
  gamma <- gamma_grid[gamma_order]
  keep <- gamma <= min(x_max, max(gamma))
  gamma <- gamma[keep]
  curves <- cbind(
    "Squared bias" = decomposition$squared_bias[gamma_order][keep],
    "Variance" = decomposition$variance[gamma_order][keep]
  )
  x <- if (log_x) log10(1 + gamma) else gamma

  if (!is.null(file)) {
    grDevices::pdf(
      file, width = 7, height = 5, family = "serif", useDingbats = FALSE
    )
  } else {
    ensure_interactive_plot_device(width = 7, height = 5)
  }
  on.exit(if (!is.null(file)) grDevices::dev.off(), add = TRUE)
  old_par <- graphics::par(
    family = "serif", lend = "round", ljoin = "round",
    mar = if (is.null(file)) c(4.2, 4.5, 1.0, 1.0) else c(7.2, 5.2, 1.2, 1.2),
    mgp = c(2.7, 0.8, 0), cex.axis = 1.15, cex.lab = 1.15
  )
  if (is.null(file)) on.exit(graphics::par(old_par), add = TRUE)

  colours <- c("#D6523C", "#0077B6")
  matplot(
    x, curves, type = "l", lty = "solid",
    lwd = 2.2, col = colours,
    xlab = if (log_x) expression(gamma~"(log scale)") else expression(gamma),
    ylab = expression("Error relative to"~beta[RL]),
    xlim = c(0, max(x)), ylim = range(0, curves, finite = TRUE),
    axes = FALSE, xaxs = "i", yaxs = "i"
  )
  if (log_x) {
    ticks <- unique(c(0, 1, 10^(0:floor(log10(max(gamma))))))
    ticks <- ticks[ticks <= max(gamma)]
    axis(1, at = log10(1 + ticks), labels = ticks)
  } else {
    axis(1)
  }
  axis(2, las = 1)
  box(bty = "l", lwd = 1.1)
  if (!is.null(best_gamma)) {
    best_gamma <- as.numeric(best_gamma)
    if (length(best_gamma) != 1L || !is.finite(best_gamma) ||
        best_gamma < min(gamma) || best_gamma > max(gamma)) {
      stop("best_gamma must be a finite value in the plotted gamma range.")
    }
    best_x <- if (log_x) log10(1 + best_gamma) else best_gamma
    abline(v = best_x, lty = "dotdash", lwd = 1.4, col = "grey20")
    plot_limits <- par("usr")
    label_on_right <- best_x <= mean(plot_limits[1:2])
    text(
      best_x + if (label_on_right) 0.02 * diff(plot_limits[1:2]) else
        -0.02 * diff(plot_limits[1:2]),
      plot_limits[4],
      labels = bquote(gamma[scriptscriptstyle(plain("CV"))] == .(round(best_gamma, 2))),
      adj = c(if (label_on_right) 0 else 1, 1), cex = 1.15
    )
  }
  legend(
    if (is.null(file)) "topright" else "bottom",
    inset = if (is.null(file)) 0.02 else c(0, -0.32), xpd = !is.null(file),
    horiz = !is.null(file), bty = "n",
    legend = colnames(curves), col = colours,
    lty = "solid", lwd = 2.2,
    cex = 1.0
  )
  invisible(file)
}

ensure_interactive_plot_device <- function(width, height) {
  if (!interactive()) return(invisible(FALSE))

  current_size <- grDevices::dev.size("in")
  needs_device <- grDevices::dev.cur() == 1L ||
    any(!is.finite(current_size)) ||
    current_size[1] < 0.8 * width ||
    current_size[2] < 0.8 * height

  if (needs_device) {
    grDevices::dev.new(width = width, height = height)
  }
  invisible(needs_device)
}

open_simulation_pdf <- function(file, width, height, family) {
  if (family == "serif") {
    grDevices::pdf(file, width = width, height = height, family = family, useDingbats = FALSE)
  } else if (Sys.info()[["sysname"]] == "Darwin" &&
             !nzchar(suppressWarnings(grDevices::grSoftVersion()[["cairo"]]))) {
    # The CRAN build on macOS can run without XQuartz. Quartz embeds the math font.
    grDevices::quartz(type = "pdf", file = file, width = width, height = height, family = family)
  } else {
    grDevices::cairo_pdf(file, width = width, height = height, family = family)
  }
}

# Draw on the PDF device and, in an interactive session, on the active screen device.
draw_paper_plot <- function(file, width, height, draw, family = "serif",
                            screen_size = c(width, height)) {
  if (!is.null(file)) {
    open_simulation_pdf(file, width, height, family)
    device <- grDevices::dev.cur()
    tryCatch(draw(FALSE), finally = grDevices::dev.off(device))
  }
  if (interactive() || is.null(file)) {
    if (grDevices::dev.cur() == 1L) grDevices::dev.new()
    previous <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(previous))
    graphics::par(mfrow = c(1, 1), family = "serif")
    scale <- min(1, grDevices::dev.size("in") / screen_size)
    graphics::par(cex = scale, mex = 1)
    draw(TRUE)
  }
  invisible(file)
}

# Fonts that contain the mathematical star and the double-struck R used in the paper.
screen_math_family <- function() {
  if (names(grDevices::dev.cur()) %in% c("pdf", "postscript")) return(par("family"))
  switch(Sys.info()[["sysname"]], Darwin = "STIXGeneral", Windows = "Cambria Math", "DejaVu Sans")
}

# Position the legend in the bottom margin, below the x-axis title.
screen_legend <- function(legend, ..., ncol = 1L, cex = 1) {
  plot_bottom <- grconvertY(0, from = "npc", to = "inches")
  line_height <- par("csi") * par("mex")
  x <- grconvertX(0.5, from = "npc", to = "user")
  y <- grconvertY(plot_bottom - 3.8 * line_height, from = "inches", to = "user")
  graphics::legend(x, y, legend = legend, ..., ncol = ncol, cex = cex,
                   xjust = 0.5, yjust = 1, xpd = NA)
}

# Both panels use the same gamma coordinates. Zero remains a CV candidate
# but has no finite coordinate on a logarithmic axis.
gamma_axis <- function(grid, x_max, log_x) {
  upper <- min(x_max, max(grid))
  keep <- grid <= upper
  if (!log_x) return(list(x = grid, keep = keep, limits = c(0, upper)))

  keep <- keep & grid > 0
  if (!any(keep)) stop("A log axis needs a positive gamma in the plotted range.")
  x <- rep(NA_real_, length(grid))
  x[keep] <- log10(grid[keep])
  limits <- c(min(x[keep]), log10(upper))
  list(x = x, keep = keep, limits = limits)
}

log_gamma_ticks <- function(limits, ticks = NULL) {
  if (is.null(ticks)) {
    powers <- seq(floor(limits[1]), ceiling(limits[2]))
    ticks <- as.vector(outer(c(1, 2, 5), 10^powers))
  }
  ticks <- ticks[ticks > 0]
  at <- log10(ticks)
  keep <- at >= limits[1] & at <= limits[2]
  axis(1, at = at[keep], labels = as.character(ticks[keep]), gap.axis = 0.4)
}

mark_selected_gamma <- function(x, value, limits, height, padding = 0.03 * diff(limits)) {
  if (!is.finite(x) || x < limits[1] || x > limits[2]) return(invisible(NULL))
  abline(v = x, lty = "dotdash", lwd = 1.4, col = "grey20")
  right <- x <= limits[1] + 0.75 * diff(limits)
  text(
    x + (if (right) padding else -padding), height,
    labels = bquote(gamma[scriptscriptstyle(plain("CV"))] == .(round(value, 2))),
    adj = c(if (right) 0 else 1, 1), cex = 1.15
  )
}

plot_cv_risk <- function(
    cv_result, gamma_grid, file = NULL, x_max = 50, rdelta = NULL,
    ci_lower = NULL, ci_upper = NULL,
    rdelta_lower = NULL, rdelta_upper = NULL,
    fold_colour = "grey35", average_colour = "black",
    fold_lty = "dotted", show_folds = TRUE, x_ticks = NULL,
    pdf_family = "STIXGeneral", log_x = FALSE) {
  foldwise <- as.matrix(cv_result$foldwise_rdelta)
  if (ncol(foldwise) != length(gamma_grid)) {
    if (nrow(foldwise) == length(gamma_grid)) {
      foldwise <- t(foldwise)
    } else {
      stop("The foldwise results do not match gamma_grid.")
    }
  }

  gamma_order <- order(gamma_grid)
  gamma <- gamma_grid[gamma_order]
  foldwise <- foldwise[, gamma_order, drop = FALSE]
  average <- as.numeric(cv_result$mean_abs_rdelta)[gamma_order]
  reorder_interval <- function(values, label) {
    if (is.null(values)) return(NULL)
    if (length(values) != length(gamma_grid)) {
      stop(label, " must have the same length as gamma_grid.")
    }
    as.numeric(values)[gamma_order]
  }
  ci_lower <- reorder_interval(ci_lower, "ci_lower")
  ci_upper <- reorder_interval(ci_upper, "ci_upper")
  rdelta_lower <- reorder_interval(rdelta_lower, "rdelta_lower")
  rdelta_upper <- reorder_interval(rdelta_upper, "rdelta_upper")
  if (!is.null(rdelta)) {
    if (length(rdelta) != length(gamma_grid)) {
      stop("rdelta must have the same length as gamma_grid.")
    }
    rdelta <- as.numeric(rdelta)[gamma_order]
  }
  best <- which.min(abs(gamma - as.numeric(cv_result$best_gamma)))
  x_max <- min(x_max, max(gamma))
  coords <- gamma_axis(gamma, x_max, log_x)
  keep <- coords$keep
  x <- coords$x[keep]
  plotted_risks <- c(
    if (show_folds) foldwise[, keep], average[keep], rdelta[keep],
    ci_lower[keep], ci_upper[keep],
    rdelta_lower[keep], rdelta_upper[keep]
  )
  risk_range <- range(if (show_folds) 0, plotted_risks, finite = TRUE)
  y_padding <- max(0.02, 0.08 * diff(risk_range))
  y_min <- if (!show_folds || risk_range[1] < 0) risk_range[1] - y_padding else 0
  y_max <- risk_range[2] + y_padding
  if (log_x && risk_range[2] > 0) {
    y_max <- max(pretty(c(0, 1.08 * risk_range[2]), n = 6))
  }
  risk_label <- if (!show_folds && is.null(rdelta)) {
    expression(widehat(R)[Delta]^"+")
  } else if (is.null(rdelta)) {
    expression(plain("\u211D")[Delta]^"+")
  } else {
    expression(plain("\u211D")[Delta]^"+"~"and"~widehat(R)[Delta])
  }

  draw_paper_plot(file, 7, 5, family = pdf_family, draw = function(interactive_plot) {
    graphics::par(
      family = if (interactive_plot) "" else pdf_family, lend = "round", ljoin = "round",
      mar = if (interactive_plot) {
        c(6.0, 4.8, 1.4, 1.8)
      } else {
        c(if (log_x) 8.8 else 8.2, 5.2, 1.2, 1.2)
      },
      mgp = c(2.7, 0.8, 0),
      cex.axis = 1.15,
      cex.lab = 1.15
    )

    plot(
      x, average[keep], type = "n",
      xlim = coords$limits, ylim = c(y_min, y_max),
      xlab = expression(gamma),
      ylab = if (log_x) "" else risk_label,
      # The double-struck R in the risk label needs a mathematical font on Quartz.
      family = if (interactive_plot && (show_folds || !is.null(rdelta))) {
        screen_math_family()
      } else par("family"),
      axes = FALSE, xaxs = "i", yaxs = "i"
    )
    if (log_x) {
      title(ylab = risk_label, line = 3.6)
      log_gamma_ticks(coords$limits, x_ticks)
    } else {
      if (is.null(x_ticks)) x_ticks <- pretty(c(0, x_max), n = 6)
      if (interactive_plot) {
        axis(1, at = x_ticks[x_ticks >= 0 & x_ticks <= x_max])
      } else {
        axis(1, at = x_ticks, labels = FALSE)
        mtext(x_ticks, side = 1, at = x_ticks, line = 0.6, cex = 1.15)
      }
    }
    axis(2, las = 1)
    box(bty = "l", lwd = 1.1)
    if (!is.null(ci_lower) && !is.null(ci_upper)) {
      polygon(
        c(x, rev(x)),
        c(ci_lower[keep], rev(ci_upper[keep])),
        border = NA, col = grDevices::adjustcolor("grey45", alpha.f = 0.18)
      )
    }
    if (!is.null(rdelta_lower) && !is.null(rdelta_upper)) {
      polygon(
        c(x, rev(x)),
        c(rdelta_lower[keep], rev(rdelta_upper[keep])),
        border = NA, col = grDevices::adjustcolor("#D6523C", alpha.f = 0.14)
      )
    }
    if (show_folds) {
      for (i in seq_len(nrow(foldwise))) {
        lines(x, foldwise[i, keep], lty = fold_lty, lwd = 1.25, col = fold_colour)
      }
    }
    lines(
      x, average[keep],
      lty = "solid", lwd = 2.2, col = average_colour
    )
    if (!is.null(rdelta)) {
      abline(h = 0, lty = "dashed", lwd = 1.1, col = "grey45")
      lines(
        x, rdelta[keep],
        lty = "longdash", lwd = 2.0, col = "#D6523C"
      )
    }
    if (log_x) {
      mark_selected_gamma(coords$x[best], gamma[best], coords$limits, 0.965 * y_max)
    } else {
      abline(v = gamma[best], lty = "dotdash", lwd = 1.4, col = "grey20")
      text(
        min(gamma[best] + 1, x_max - 8), y_max,
        labels = bquote(gamma[scriptscriptstyle(plain("CV"))] == .(round(gamma[best], 2))),
        adj = c(0, 1), cex = 1.15
      )
    }
    legend_labels <- if (log_x) c("Average", "Fold-specific") else
      expression("Average", "Fold-specific")
    legend_types <- c("solid", fold_lty)
    legend_widths <- c(2.2, 1.25)
    legend_colours <- c(average_colour, fold_colour)
    if (!is.null(rdelta)) {
      legend_labels <- c(legend_labels, expression(widehat(R)[Delta]))
      legend_types <- c(legend_types, "longdash")
      legend_widths <- c(legend_widths, 2.0)
      legend_colours <- c(legend_colours, "#D6523C")
    }
    if (!show_folds) {
      legend_labels <- as.character(legend_labels[-2L])
      legend_types <- legend_types[-2L]
      legend_widths <- legend_widths[-2L]
      legend_colours <- legend_colours[-2L]
    }
    if (interactive_plot) {
      screen_legend(
        legend = legend_labels, ncol = length(legend_labels),
        lty = legend_types, lwd = legend_widths,
        col = legend_colours, bty = "n", cex = 1.0
      )
    } else {
      plot_limits <- par("usr")
      offset <- if (log_x) 0.31 else 0.24
      legend(
        x = mean(plot_limits[1:2]),
        y = plot_limits[3] - offset * diff(plot_limits[3:4]),
        xjust = 0.5, yjust = 1, xpd = NA, horiz = TRUE,
        legend = legend_labels,
        lty = legend_types, lwd = legend_widths,
        col = legend_colours, bty = "n", cex = 1.0
      )
    }
  })
}

plot_beta_path <- function(
    beta_gamma, gamma_grid, beta_cp, best_gamma, file = NULL,
    beta_true = NULL, x_max = 50,
    beta_lower = NULL, beta_upper = NULL,
    legend_ncol = NULL, legend_cex = 1.0,
    legend_align = c("center", "left"),
    legend_y_offset = 0.24,
    pdf_width = 7, pdf_height = 5, bottom_margin = 8.2,
    y_limits = NULL, coefficient_names = NULL,
    reference_label = "star", truth_label = "true", log_x = FALSE,
    function_notation = FALSE, pdf_family = "STIXGeneral") {
  legend_align <- match.arg(legend_align)
  colours <- c("#D6523C", "#0077B6")
  if (nrow(beta_gamma) > 2) {
    colours <- grDevices::hcl.colors(nrow(beta_gamma), "Dark 3")
  }
  x_max <- min(x_max, max(gamma_grid))
  coords <- gamma_axis(gamma_grid, x_max, log_x)
  keep <- coords$keep
  x_values <- coords$x
  best <- which.min(abs(gamma_grid - best_gamma))
  if (xor(is.null(beta_lower), is.null(beta_upper))) {
    stop("Both beta_lower and beta_upper must be supplied.")
  }
  if (!is.null(coefficient_names) &&
      length(coefficient_names) != nrow(beta_gamma)) {
    stop("coefficient_names must match the number of coefficient paths.")
  }
  if (!reference_label %in% c("star", "RL", "CP", "AR")) {
    stop("reference_label must be 'star', 'RL', 'CP', or 'AR'.")
  }
  if (!truth_label %in% c("true", "CP")) {
    stop("truth_label must be either 'true' or 'CP'.")
  }
  if (!is.null(beta_lower) &&
      (!all(dim(beta_lower) == dim(beta_gamma)) ||
       !all(dim(beta_upper) == dim(beta_gamma)))) {
    stop("The beta confidence bands must match beta_gamma.")
  }
  data_limits <- range(
    beta_gamma[, keep], beta_cp, beta_true,
    if (!is.null(beta_lower)) beta_lower[, keep],
    if (!is.null(beta_upper)) beta_upper[, keep],
    finite = TRUE
  )
  limits <- if (is.null(y_limits)) {
    data_limits + c(-0.08, 0.16)
  } else {
    if (length(y_limits) != 2L || any(!is.finite(y_limits)) ||
        y_limits[1] >= y_limits[2]) {
      stop("y_limits must contain two increasing finite values.")
    }
    as.numeric(y_limits)
  }

  label_count <- nrow(beta_gamma) * if (is.null(beta_true)) 2L else 3L
  screen_columns <- if (is.null(legend_ncol)) ceiling(label_count / 2) else legend_ncol
  screen_rows <- ceiling(label_count / screen_columns)

  draw_paper_plot(file, pdf_width, pdf_height, family = pdf_family, draw = function(interactive_plot) {
    graphics::par(
      family = if (interactive_plot) "" else pdf_family, lend = "round", ljoin = "round",
      mar = if (interactive_plot) {
        c(4.3 + 1.8 * screen_rows, 4.8, 1.4, 1.8)
      } else {
        c(bottom_margin, 5.2, 1.2, 1.2)
      },
      mgp = c(2.7, 0.8, 0),
      cex.axis = 1.15,
      cex.lab = 1.15
    )

    matplot(
      x_values[keep], t(beta_gamma[, keep, drop = FALSE]),
      type = "l", lty = "solid", lwd = 2.0, col = colours,
      xlim = coords$limits, ylim = limits,
      xlab = expression(gamma),
      ylab = if (function_notation) expression(beta(gamma)) else expression(beta[gamma]),
      axes = FALSE, xaxs = "i"
    )
    if (!is.null(beta_lower) && !is.null(beta_upper)) {
      for (j in seq_len(nrow(beta_gamma))) {
        polygon(
          c(x_values[keep], rev(x_values[keep])),
          c(beta_lower[j, keep], rev(beta_upper[j, keep])),
          border = NA, col = grDevices::adjustcolor(colours[j], alpha.f = 0.16)
        )
      }
      matlines(
        x_values[keep], t(beta_gamma[, keep, drop = FALSE]),
        lty = "solid", lwd = 2.0, col = colours
      )
    }
    if (log_x) {
      log_gamma_ticks(coords$limits)
    } else {
      gamma_ticks <- pretty(c(0, x_max), n = 5)
      gamma_ticks <- unique(c(0, gamma_ticks[gamma_ticks > 0 & gamma_ticks < x_max], x_max))
      axis(1, at = gamma_ticks)
    }
    axis(2, las = 1)
    box(bty = "l", lwd = 1.1)
    abline(h = beta_cp, col = colours, lty = "dotted", lwd = 1.6)
    if (!is.null(beta_true)) {
      abline(h = beta_true, col = colours, lty = "longdash", lwd = 1.6)
    }
    mark_selected_gamma(
      x_values[best], gamma_grid[best], coords$limits, limits[2],
      padding = 0.03 * max(abs(coords$limits))
    )

    path_labels <- lapply(seq_len(nrow(beta_gamma)), function(i) {
      index <- if (is.null(coefficient_names)) i else as.name(coefficient_names[i])
      if (function_notation) return(bquote(hat(beta)[.(index)](gamma)))
      bquote(hat(beta)[gamma * "," * .(index)])
    })
    cp_labels <- lapply(seq_len(nrow(beta_gamma)), function(i) {
      index <- if (is.null(coefficient_names)) i else as.name(coefficient_names[i])
      if (function_notation && reference_label == "star") return(bquote(hat(beta)[.(index)]^"*"))
      if (reference_label == "CP") {
        bquote(hat(beta)[scriptscriptstyle(plain("CP")) * "," * .(index)])
      } else if (reference_label == "AR") {
        bquote(hat(beta)[infinity * "," * .(index)]^scriptscriptstyle(plain("AR")))
      } else if (interactive_plot && names(grDevices::dev.cur()) %in% c("pdf", "postscript")) {
        bquote(hat(beta)[.(index)]^symbol("*"))
      } else {
        bquote(hat(beta)[.(index)]^"\u22C6")
      }
    })
    legend_labels <- as.expression(c(path_labels, cp_labels))
    legend_colours <- c(colours, colours)
    legend_types <- c(rep("solid", nrow(beta_gamma)), rep("dotted", nrow(beta_gamma)))

    if (!is.null(beta_true)) {
      true_labels <- lapply(seq_len(nrow(beta_gamma)), function(i) {
        index <- if (is.null(coefficient_names)) i else as.name(coefficient_names[i])
        if (function_notation && truth_label == "CP") return(bquote(beta[.(index) * ",CP"]))
        if (truth_label == "CP") {
          bquote(beta[scriptscriptstyle(plain("CP")) * "," * .(index)])
        } else {
          bquote(beta[.(index) * ",true"])
        }
      })
      legend_labels <- as.expression(c(path_labels, cp_labels, true_labels))
      legend_colours <- c(colours, colours, colours)
      legend_types <- c(
        rep("solid", nrow(beta_gamma)), rep("dotted", nrow(beta_gamma)),
        rep("longdash", nrow(beta_gamma))
      )
    }
    legend_arguments <- list(
      legend = legend_labels, col = legend_colours,
      lty = legend_types,
      lwd = c(rep(2.0, nrow(beta_gamma)), rep(1.6, length(legend_types) - nrow(beta_gamma))),
      bty = "n", cex = legend_cex
    )
    if (interactive_plot) {
      graphics::par(family = screen_math_family())
      do.call(screen_legend, c(legend_arguments, list(ncol = screen_columns)))
      return(invisible(NULL))
    }
    plot_limits <- par("usr")
    if (legend_align == "left") {
      legend_arguments$x <- plot_limits[1] - 0.13 * diff(plot_limits[1:2])
      legend_arguments$xjust <- 0
    } else {
      legend_arguments$x <- mean(plot_limits[1:2])
      legend_arguments$xjust <- 0.5
    }
    legend_arguments$y <- plot_limits[3] -
      legend_y_offset * diff(plot_limits[3:4])
    legend_arguments$yjust <- 1
    legend_arguments$xpd <- NA
    if (is.null(legend_ncol)) {
      legend_arguments$horiz <- TRUE
    } else {
      legend_arguments$ncol <- legend_ncol
    }
    do.call(legend, legend_arguments)
  })
}

plot_correlation_matrix <- function(
    correlation_matrix, file = NULL, variable_names = colnames(correlation_matrix),
    pdf_width = 11, pdf_height = 10) {
  correlation_matrix <- as.matrix(correlation_matrix)
  if (nrow(correlation_matrix) != ncol(correlation_matrix)) {
    stop("correlation_matrix must be square.")
  }
  p <- nrow(correlation_matrix)
  if (is.null(variable_names) || length(variable_names) != p) {
    variable_names <- seq_len(p)
  }

  if (!is.null(file)) {
    grDevices::pdf(
      file, width = pdf_width, height = pdf_height,
      family = "serif", useDingbats = FALSE
    )
    on.exit(grDevices::dev.off(), add = TRUE)
  }

  old_par <- graphics::par(
    mar = c(1.2, 1.2, 1.2, 1.2), family = "serif", xpd = NA
  )
  if (is.null(file)) on.exit(graphics::par(old_par), add = TRUE)
  graphics::plot.new()
  graphics::plot.window(
    xlim = c(-3.2, p + 0.8), ylim = c(-3.2, p + 1.8), asp = 1
  )

  palette <- grDevices::colorRampPalette(
    c("#7f0000", "#d7301f", "#f7f7f7", "#6baed6", "#08306b")
  )(201)
  colour_index <- function(value) {
    pmax(1, pmin(201, round((value + 1) * 100) + 1))
  }

  for (i in seq_len(p)) {
    y <- p - i + 1
    for (j in seq_len(i)) {
      value <- correlation_matrix[i, j]
      cell_colour <- if (is.finite(value)) {
        palette[colour_index(value)]
      } else {
        "grey85"
      }
      graphics::rect(
        j - 0.5, y - 0.5, j + 0.5, y + 0.5,
        col = cell_colour, border = NA
      )
    }
  }

  label_cex <- min(0.78, 14 / p)
  for (i in seq_len(p)) {
    y <- p - i + 1
    graphics::text(
      0.32, y, variable_names[i], adj = c(1, 0.5), cex = label_cex
    )
    graphics::text(
      i, p - i + 1 + 0.72, variable_names[i],
      srt = 45, adj = c(0, 0.5), cex = label_cex
    )
  }

  legend_left <- 1
  legend_right <- p
  legend_bottom <- -1.75
  legend_top <- -1.15
  legend_edges <- seq(legend_left, legend_right, length.out = 202)
  for (k in seq_len(201)) {
    graphics::rect(
      legend_edges[k], legend_bottom, legend_edges[k + 1], legend_top,
      col = palette[k], border = NA
    )
  }
  graphics::rect(
    legend_left, legend_bottom, legend_right, legend_top,
    border = "black", lwd = 0.6
  )
  legend_values <- seq(-1, 1, by = 0.2)
  legend_x <- legend_left + (legend_values + 1) / 2 *
    (legend_right - legend_left)
  graphics::segments(
    legend_x, legend_bottom, legend_x, legend_bottom - 0.16,
    lwd = 0.6
  )
  graphics::text(
    legend_x, legend_bottom - 0.34,
    labels = format(legend_values, trim = TRUE), cex = 0.68
  )
  invisible(correlation_matrix)
}

plot_direct_cause_graph <- function(
    causes, beta_hat, response_sd, file = NULL) {
  if (length(causes) != length(beta_hat)) {
    stop("causes and beta_hat must have the same length.")
  }
  if (!is.finite(response_sd) || response_sd <= 0) {
    stop("response_sd must be positive.")
  }

  standardized_effect <- as.numeric(beta_hat) / response_sd
  magnitude <- abs(standardized_effect)
  edge_width <- if (max(magnitude) > 0) {
    1 + 7 * magnitude / max(magnitude)
  } else {
    rep(1, length(magnitude))
  }
  edge_colour <- ifelse(
    standardized_effect >= 0, "#D6523C", "#0077B6"
  )

  if (!is.null(file)) {
    grDevices::pdf(
      file, width = 8, height = 5.5,
      family = "serif", useDingbats = FALSE
    )
  }
  on.exit(if (!is.null(file)) grDevices::dev.off(), add = TRUE)
  old_par <- graphics::par(
    family = "serif", mar = c(1.5, 1.5, 1.5, 1.5),
    lend = "round", xpd = NA
  )
  if (is.null(file)) on.exit(graphics::par(old_par), add = TRUE)

  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), asp = 1)
  cause_y <- seq(0.86, 0.14, length.out = length(causes))
  target_y <- 0.5

  for (i in seq_along(causes)) {
    arrows(
      0.28, cause_y[i], 0.71, target_y,
      length = 0.1, angle = 22,
      lwd = edge_width[i], col = edge_colour[i]
    )
    text(
      0.49, (cause_y[i] + target_y) / 2,
      labels = sprintf("%+.3f", standardized_effect[i]),
      col = edge_colour[i], cex = 0.82,
      pos = if (cause_y[i] >= target_y) 3 else 1,
      offset = 0.25
    )
  }

  rect(0.08, cause_y - 0.045, 0.27, cause_y + 0.045, col = "white")
  cause_labels <- as.expression(lapply(causes, function(cause) {
    if (grepl("^l_[0-9]+$", cause)) {
      index <- sub("^l_", "", cause)
      bquote(L[.(index)])
    } else {
      as.name(cause)
    }
  }))
  text(0.175, cause_y, labels = cause_labels, cex = 0.95)
  rect(0.72, target_y - 0.075, 0.9, target_y + 0.075, col = "white")
  text(0.81, target_y, labels = expression(Y == tilde(I)[2]), cex = 1.1)

  legend(
    "bottom", inset = -0.02, horiz = TRUE, bty = "n",
    legend = c("Positive", "Negative"),
    col = c("#D6523C", "#0077B6"), lwd = 3, cex = 0.85
  )
  invisible(data.frame(
    cause = causes,
    beta_hat = as.numeric(beta_hat),
    standardized_effect = standardized_effect,
    edge_width = edge_width
  ))
}

# Signed-log histogram for the RNA experiment (Figure 7).
write_mse_difference_histogram <- function(result, file) {
  current_data <- result$data
  mse_difference <- current_data$OLS - current_data$CV
  mse_difference <- mse_difference[is.finite(mse_difference)]
  if (!length(mse_difference)) stop("No finite MSE differences to plot.")

  x_label <- expression(
    MSE(hat(beta)[OLS]) - MSE(hat(beta)[gamma[scriptscriptstyle(plain("CV"))]])
  )
  # A scale of 0.001 MSE units resolves differences near zero in the n = 100 sample.
  transform_difference <- function(x) sign(x) * log1p(abs(x) / 0.001) / log(10)
  plotted_difference <- transform_difference(mse_difference)

  # Make zero a bin edge so improvements and losses occupy separate bins.
  limits <- range(0, plotted_difference)
  left_bins <- max(1L, min(79L, round(80 * abs(limits[1]) / max(diff(limits), 1e-12))))
  bin_width <- max(-limits[1] / left_bins, limits[2] / (80L - left_bins), 1e-12)
  common_breaks <- seq.int(-left_bins, 80L - left_bins) * bin_width
  raw_ticks <- c(-0.01, -0.001, 0, 0.001, 0.01, 0.1)
  x_ticks <- transform_difference(raw_ticks)
  tick_labels <- formatC(raw_ticks, format = "fg", digits = 3)
  total_counts <- graphics::hist(
    plotted_difference, breaks = common_breaks, plot = FALSE
  )$counts

  draw_paper_plot(file, 6.3, 5.2, draw = function(screen) {
    graphics::par(
      family = "serif", mar = c(5.0, 5.0, 1.2, 0.8), bty = "l",
      cex.axis = 1.15, cex.lab = 1.20
    )

    graphics::plot(
      NA, NA, type = "n",
      xlim = range(common_breaks), ylim = c(0, max(total_counts) * 1.08),
      xlab = x_label,
      ylab = "Frequency", main = "", bty = "l", xaxt = "n",
      yaxs = "i"
    )
    graphics::rect(
      xleft = common_breaks[-length(common_breaks)], ybottom = 0,
      xright = common_breaks[-1L], ytop = total_counts,
      col = "#ABB1B5", border = "#858A8C", lwd = 0.25
    )
    graphics::abline(v = 0, lty = 2, lwd = 2.2, col = "black")
    graphics::axis(1, at = x_ticks, labels = trimws(tick_labels),
                   gap.axis = 0)
    graphics::box(bty = "l")
  })
}

format_chamber_group_test_p_value <- function(value) {
  if (is.finite(value)) {
    format.pval(value, digits = 3, eps = 1e-4)
  } else {
    "NA"
  }
}

write_chamber_hotelling_t_squared_tests_pdf <- function(
    table, file, gamma, model_description) {
  significance_level <- attr(table, "significance_level")
  residual_degrees_of_freedom <- attr(table, "residual_degrees_of_freedom")
  if (is.null(significance_level) || is.null(residual_degrees_of_freedom)) {
    stop("The grouped-test table is missing its test metadata.")
  }
  if (length(model_description) != 1L || !nzchar(model_description)) {
    stop("model_description must be a non-empty string.")
  }

  draw_paper_plot(file, 14, max(8, 0.42 * nrow(table) + 3.2), draw = function(screen) {
    graphics::par(mar = c(0.8, 0.5, 3.1, 0.5), family = "serif")
    graphics::plot.new()
    row_count <- nrow(table)
    graphics::plot.window(xlim = c(0, 1), ylim = c(0, row_count + 2.5))
    column_x <- c(0.02, 0.15, 0.28, 0.40, 0.53, 0.66, 0.79, 0.97)
    alignment <- c(0, rep(1, length(column_x) - 1L))
    headers <- c(
      "Covariate", "Terms", "OLS T2", "OLS p", "OLS H0",
      "CV T2", "CV p", "CV H0"
    )
    header_y <- row_count + 1.4
    for (column_index in seq_along(column_x)) {
      graphics::text(
        column_x[column_index], header_y, headers[column_index],
        adj = c(alignment[column_index], 0.5), font = 2, cex = 0.68
      )
    }
    graphics::segments(0.015, header_y - 0.48, 0.985, header_y - 0.48)

    for (row_index in seq_len(row_count)) {
      current <- table[row_index, ]
      row_y <- row_count - row_index + 0.55
      row_colour <- if (current$is_direct_cause) "red3" else "black"
      values <- c(
        current$variable,
        current$terms,
        formatC(current$OLS_T2, format = "f", digits = 3),
        format_chamber_group_test_p_value(current$OLS_p),
        if (current$OLS_reject) "reject" else "do not reject",
        formatC(current$CV_T2, format = "f", digits = 3),
        format_chamber_group_test_p_value(current$CV_p),
        if (current$CV_reject) "reject" else "do not reject"
      )
      for (column_index in seq_along(column_x)) {
        graphics::text(
          column_x[column_index], row_y, values[column_index],
          adj = c(alignment[column_index], 0.5),
          col = row_colour, cex = 0.63
        )
      }
    }

    graphics::mtext(
      paste0(
        "Hotelling T squared: OLS versus CV (", model_description,
        ", gamma_CV = ", format(gamma, digits = 6), ")"
      ),
      side = 3, line = 1.45, font = 2, cex = 1.05
    )
    graphics::mtext(
      paste0(
        "T2 = beta[J]' V[J,J]^{-1} beta[J]; F approximation = T2 / rank(V[J,J]); ",
        "df2 = ", residual_degrees_of_freedom,
        "; decisions use alpha = ", format(significance_level, digits = 3),
        "; direct causes in red"
      ),
      side = 3, line = 0.15, cex = 0.68
    )
  })
}
