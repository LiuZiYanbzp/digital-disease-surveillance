######################################################################################
# ROC-based warning-threshold analysis
# Run this script after 03_lognormal_mean_value_fit.R in the same R session.
# Required objects: var_citynoise, var_cityoutbreak, sei_values, mytheme.
######################################################################################

required_objects <- c("var_citynoise", "var_cityoutbreak", "sei_values", "mytheme")
missing_objects <- required_objects[!vapply(required_objects, exists, logical(1), inherits = TRUE)]
if (length(missing_objects) > 0) {
  stop("Please run 03_lognormal_mean_value_fit.R first. Missing objects: ",
       paste(missing_objects, collapse = ", "))
}

roc_dir <- "D:/covid/data/figs/update/roc"
dir.create(roc_dir, recursive = TRUE, showWarnings = FALSE)

var <- full_join(var_citynoise, var_cityoutbreak, by = c("CODE" = "CODE"))
if (ncol(var) != 13L) {
  stop("Unexpected var_citynoise/var_cityoutbreak structure: expected 13 joined columns.")
}
colnames(var) <- c("mean_covid_noise","sd_covid_noise","kurtosis_covid_noise",
                   "mean_covidsy_noise","sd_covidsy_noise","kurtosis_covidsy_noise","CODE",
                   "mean_covid_signal","sd_covid_signal","kurtosis_covid_signal",
                   "mean_covidsy_signal","sd_covidsy_signal","kurtosis_covidsy_signal")
var$CODE <- as.character(var$CODE)

sei_table <- as.data.frame(sei_values[,c("CODE","sei")])
sei_table$CODE <- as.character(sei_table$CODE)
sei_table$sei <- as.numeric(sei_table$sei)

# Equal numbers of simulated Noise and Signal observations imply equal class priors.
# Precision and F1 below are therefore calculated under a balanced 1:1 class prevalence.
mean_cl_normal <- function(x, conf.int = 0.95) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n == 0L) return(data.frame(y = NA_real_, ymin = NA_real_, ymax = NA_real_))
  estimate <- mean(x)
  if (n < 2L) return(data.frame(y = estimate, ymin = NA_real_, ymax = NA_real_))
  se <- stats::sd(x) / sqrt(n)
  delta <- stats::qt((1 + conf.int) / 2, df = n - 1) * se
  data.frame(y = estimate, ymin = estimate - delta, ymax = estimate + delta)
}

make_roc <- function(code, meanlog_noise, sdlog_noise,
                     meanlog_signal, sdlog_signal, keyword) {
  pars <- c(meanlog_noise, sdlog_noise, meanlog_signal, sdlog_signal)
  if (any(!is.finite(pars)) || sdlog_noise < 0 || sdlog_signal < 0) {
    return(NULL)
  }

  set.seed(1234)
  samples_curve1 <- rlnorm(1000, meanlog = meanlog_noise, sdlog = sdlog_noise)
  samples_curve2 <- rlnorm(1000, meanlog = meanlog_signal, sdlog = sdlog_signal)

  roc_data <- data.frame(threshold = seq(0, 1000, by = 0.01))
  roc_data$true_positive_rate <- vapply(roc_data$threshold, function(threshold) {
    mean(samples_curve2 > threshold)
  }, numeric(1))
  roc_data$false_positive_rate <- vapply(roc_data$threshold, function(threshold) {
    mean(samples_curve1 > threshold)
  }, numeric(1))
  roc_data$youden <- roc_data$true_positive_rate - roc_data$false_positive_rate
  roc_data$precision <- ifelse(
    roc_data$true_positive_rate + roc_data$false_positive_rate > 0,
    roc_data$true_positive_rate /
      (roc_data$true_positive_rate + roc_data$false_positive_rate),
    NA_real_
  )
  roc_data$recall <- roc_data$true_positive_rate
  roc_data$f1 <- ifelse(
    is.finite(roc_data$precision) &
      roc_data$precision + roc_data$recall > 0,
    2 * roc_data$precision * roc_data$recall /
      (roc_data$precision + roc_data$recall),
    NA_real_
  )

  # The threshold grid is increasing, so both TPR and FPR are non-increasing.
  AUC <- sum((head(roc_data$false_positive_rate, -1) -
                tail(roc_data$false_positive_rate, -1)) *
               (head(roc_data$true_positive_rate, -1) +
                  tail(roc_data$true_positive_rate, -1)) / 2)

  # Select the first threshold achieving FPR <= 5%.
  false1_idx <- which(roc_data$false_positive_rate <= 0.05)
  if (length(false1_idx) > 0) {
    false1_idx <- min(false1_idx)
    false1 <- roc_data$threshold[false1_idx]
    false1_tpr <- roc_data$true_positive_rate[false1_idx]
  } else {
    false1 <- NA_real_
    false1_tpr <- NA_real_
  }

  # Select the largest threshold retaining TPR >= 95%.
  false2_idx <- which(roc_data$true_positive_rate >= 0.95)
  if (length(false2_idx) > 0) {
    false2_idx <- max(false2_idx)
    false2 <- roc_data$threshold[false2_idx]
    false2_fpr <- roc_data$false_positive_rate[false2_idx]
  } else {
    false2 <- NA_real_
    false2_fpr <- NA_real_
  }

  f1_idx <- if (any(is.finite(roc_data$f1))) which.max(roc_data$f1) else NA_integer_
  youden_idx <- if (any(is.finite(roc_data$youden))) which.max(roc_data$youden) else NA_integer_

  get_value <- function(x, index) {
    if (length(index) == 0L || is.na(index)) NA_real_ else x[index]
  }

  summary_row <- data.frame(
    CODE = code,
    false1 = false1,
    false1_true_positive_rate = false1_tpr,
    false2 = false2,
    false2_false_positive_rate = false2_fpr,
    f1_true_positive_rate = get_value(roc_data$true_positive_rate, f1_idx),
    f1_false_positive_rate = get_value(roc_data$false_positive_rate, f1_idx),
    f1_threshold = get_value(roc_data$threshold, f1_idx),
    youden_true_positive_rate = get_value(roc_data$true_positive_rate, youden_idx),
    youden_false_positive_rate = get_value(roc_data$false_positive_rate, youden_idx),
    youden_threshold = get_value(roc_data$threshold, youden_idx),
    area_under_curve = AUC,
    stringsAsFactors = FALSE
  )

  write.csv(roc_data,
            file = paste(roc_dir, "/Fig noise_", code, "_", keyword, ".csv", sep = ""),
            row.names = FALSE)

  png(filename = paste(roc_dir, "/Fig noise_roc_", code, "_", keyword, ".png", sep = ""),
      width = 480, height = 480)
  plot(roc_data$false_positive_rate, roc_data$true_positive_rate,
       type = "l", xlim = c(0,1), ylim = c(0,1),
       xlab = "False-positive rate", ylab = "True-positive rate")
  dev.off()

  png(filename = paste(roc_dir, "/Fig noise_f1_", code, "_", keyword, ".png", sep = ""),
      width = 480, height = 480)
  plot(roc_data$threshold, roc_data$f1, type = "l",
       xlab = "Search index threshold", ylab = "F1 score")
  dev.off()

  png(filename = paste(roc_dir, "/Fig noise_youden_", code, "_", keyword, ".png", sep = ""),
      width = 480, height = 480)
  plot(roc_data$threshold, roc_data$youden, type = "l",
       xlab = "Search index threshold", ylab = "Youden index")
  dev.off()

  list(summary = summary_row, roc = roc_data)
}

# COVID-19 search index
var_covid <- var[
  is.finite(var$mean_covid_noise) & is.finite(var$sd_covid_noise) &
    is.finite(var$mean_covid_signal) & is.finite(var$sd_covid_signal) &
    var$sd_covid_noise >= 0 & var$sd_covid_signal >= 0,
  , drop = FALSE
]
if (nrow(var_covid) == 0L) stop("No cities have complete COVID Noise/Signal distribution parameters.")

covid_results <- vector("list", nrow(var_covid))
roc_results_covid <- list()
for (i in seq_len(nrow(var_covid))) {
  code <- var_covid$CODE[i]
  result <- make_roc(code,
                     var_covid$mean_covid_noise[i], var_covid$sd_covid_noise[i],
                     var_covid$mean_covid_signal[i], var_covid$sd_covid_signal[i],
                     "covid")
  if (!is.null(result)) {
    covid_results[[i]] <- result$summary
    roc_results_covid[[code]] <- result$roc
  }
  print(i)
}

covid_warning <- bind_rows(covid_results)
write.csv(covid_warning, file = "D:/covid/data/warning_covid.csv", row.names = FALSE)

# COVID-19 symptom-related search index
var_covidsy <- var[
  is.finite(var$mean_covidsy_noise) & is.finite(var$sd_covidsy_noise) &
    is.finite(var$mean_covidsy_signal) & is.finite(var$sd_covidsy_signal) &
    var$sd_covidsy_noise >= 0 & var$sd_covidsy_signal >= 0,
  , drop = FALSE
]
if (nrow(var_covidsy) == 0L) stop("No cities have complete symptom-related Noise/Signal distribution parameters.")

covidsy_results <- vector("list", nrow(var_covidsy))
roc_results_covidsy <- list()
for (i in seq_len(nrow(var_covidsy))) {
  code <- var_covidsy$CODE[i]
  result <- make_roc(code,
                     var_covidsy$mean_covidsy_noise[i], var_covidsy$sd_covidsy_noise[i],
                     var_covidsy$mean_covidsy_signal[i], var_covidsy$sd_covidsy_signal[i],
                     "covidsy")
  if (!is.null(result)) {
    covidsy_results[[i]] <- result$summary
    roc_results_covidsy[[code]] <- result$roc
  }
  print(i)
}

covidsy_warning <- bind_rows(covidsy_results)
write.csv(covidsy_warning, file = "D:/covid/data/warning_covidsy.csv", row.names = FALSE)

# Join ROC curves with SEI for city-level visualisation.
roc_covid_long <- bind_rows(lapply(names(roc_results_covid), function(code) {
  out <- roc_results_covid[[code]]
  out$CODE <- code
  out
}))
roc_covid_long <- inner_join(roc_covid_long, sei_table, by = "CODE")
if (nrow(roc_covid_long) > 0L && diff(range(roc_covid_long$sei, na.rm = TRUE)) > 0) {
  roc_covid_long$sei <- (roc_covid_long$sei - min(roc_covid_long$sei, na.rm = TRUE)) /
    (max(roc_covid_long$sei, na.rm = TRUE) - min(roc_covid_long$sei, na.rm = TRUE))
}

# Retain the original city exclusions for the F1 curve display.
confusion_metrix <- roc_covid_long
confusion_metrix$f1[confusion_metrix$CODE %in% c("511000","520500","231200","540300")] <- NA_real_
confusion_metrix <- confusion_metrix[!is.na(confusion_metrix$f1), , drop = FALSE]
confusion_metrix$balanced_accuracy <- (confusion_metrix$true_positive_rate +
                                         (1 - confusion_metrix$false_positive_rate)) / 2

ggplot(confusion_metrix) +
  geom_line(aes(x = threshold, y = balanced_accuracy, group = CODE, color = sei), linewidth = 0.71) +
  scale_color_gradient(low = "#8e2ff0", high = "#f9d707") +
  labs(x = "Search index warning threshold", y = "Balanced accuracy") +
  mytheme

ggplot(confusion_metrix) +
  geom_line(aes(x = threshold, y = recall, group = CODE, color = sei), linewidth = 0.71) +
  scale_color_gradient(low = "#8e2ff0", high = "#f9d707") +
  labs(x = "Search index warning threshold", y = "Recall") +
  mytheme

ggplot(confusion_metrix) +
  geom_line(aes(x = threshold, y = f1, group = CODE, color = sei), linewidth = 0.71) +
  scale_color_gradient(low = "#8e2ff0", high = "#f9d707") +
  labs(x = "Search index warning threshold", y = "F1 score") +
  mytheme

# SEI associations for the COVID-19 search index.
covid_warning <- inner_join(covid_warning, sei_table, by = "CODE")
covid_warning <- covid_warning[!is.na(covid_warning$false1), , drop = FALSE]
covid_warning$false1[covid_warning$CODE %in% c("451400","540200","450600","460400","540300","510900")] <- NA_real_
covid_warning <- covid_warning[!is.na(covid_warning$false1), , drop = FALSE]
if (nrow(covid_warning) > 1L && diff(range(covid_warning$sei, na.rm = TRUE)) > 0) {
  covid_warning$sei <- (covid_warning$sei - min(covid_warning$sei, na.rm = TRUE)) /
    (max(covid_warning$sei, na.rm = TRUE) - min(covid_warning$sei, na.rm = TRUE))
}

if (nrow(covid_warning) >= 10L && length(unique(covid_warning$sei)) > 3L) {
  model <- mgcv::gam(area_under_curve ~ s(sei), data = covid_warning)
  print(summary(model))
  plot(residuals.gam(model))

  set.seed(123)
  newd <- data.frame(sei = runif(1000, min = 0, max = 1))
  d1 <- predict.gam(model, newd, se.fit = TRUE)
  predict_curve <- data.frame(x_pred = newd$sei, y_mean = d1$fit, y_sd = d1$se.fit)
  predict_curve$y_low <- predict_curve$y_mean - 2 * predict_curve$y_sd
  predict_curve$y_high <- predict_curve$y_mean + 2 * predict_curve$y_sd

  ggplot() +
    geom_point(data = covid_warning, mapping = aes(x = sei, y = area_under_curve),
               size = 2.5, color = "#f0c9cd") +
    geom_line(data = predict_curve, mapping = aes(x = x_pred, y = y_mean),
              color = "#cb3e4d", alpha = 0.9, linewidth = 1.1) +
    geom_ribbon(data = predict_curve,
                mapping = aes(x = x_pred, ymin = y_low, ymax = y_high),
                alpha = 0.15, linetype = 2, linewidth = 0.75,
                color = "#cb3e4d", fill = NA) +
    labs(x = "socio-economic index (SEI)", y = "Area under curve") +
    scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
    mytheme
}

ggplot(covid_warning, aes(x = sei)) +
  geom_point(aes(y = false1), color = "#a5dff9", size = 2.5, alpha = 0.8) +
  geom_point(aes(y = false2), color = "#ef5285", size = 2.5, alpha = 0.8) +
  geom_point(aes(y = f1_threshold), color = "#60c5ba", size = 2.5, alpha = 0.8) +
  geom_point(aes(y = youden_threshold), color = "#feee7d", size = 2.5, alpha = 0.8) +
  geom_smooth(aes(y = false1), color = "#a5dff9", linewidth = 1.5, alpha = 0.2, method = "gam") +
  geom_smooth(aes(y = false2), color = "#ef5285", linewidth = 1.5, alpha = 0.2, method = "gam") +
  geom_smooth(aes(y = f1_threshold), color = "#60c5ba", linewidth = 1.5, alpha = 0.2, method = "gam") +
  geom_smooth(aes(y = youden_threshold), color = "#feee7d", linewidth = 1.5, alpha = 0.2, method = "gam") +
  labs(x = "Socio-economic index (SEI)", y = "Warning threshold") +
  scale_y_continuous(limits = c(0,350), breaks = seq(0,350,50)) +
  mytheme

# SEI associations for the symptom-related search index.
covidsy_warning <- inner_join(covidsy_warning, sei_table, by = "CODE")
covidsy_warning <- covidsy_warning[!is.na(covidsy_warning$false1), , drop = FALSE]

ggplot(covidsy_warning, aes(x = sei, y = false1_true_positive_rate)) +
  geom_point() +
  labs(x = "Socio-economic index", y = "False1 - true positive rate") +
  mytheme

ggplot(covidsy_warning, aes(x = sei, y = false2_false_positive_rate)) +
  geom_point() +
  labs(x = "Socio-economic index", y = "False2 - false positive rate") +
  mytheme

ggplot(covidsy_warning, aes(x = sei, y = area_under_curve)) +
  geom_point() +
  labs(x = "Socio-economic index", y = "Area under curve") +
  mytheme

ggplot(covidsy_warning, aes(x = sei)) +
  geom_point(aes(y = false1), color = "#a5dff9", size = 2.5, alpha = 0.8) +
  geom_point(aes(y = false2), color = "#ef5285", size = 2.5, alpha = 0.8) +
  geom_point(aes(y = f1_threshold), color = "#60c5ba", size = 2.5, alpha = 0.8) +
  geom_point(aes(y = youden_threshold), color = "#feee7d", size = 2.5, alpha = 0.8) +
  geom_smooth(aes(y = false1), color = "#a5dff9", linewidth = 1.5, alpha = 0.2, method = "gam") +
  geom_smooth(aes(y = false2), color = "#ef5285", linewidth = 1.5, alpha = 0.2, method = "gam") +
  geom_smooth(aes(y = f1_threshold), color = "#60c5ba", linewidth = 1.5, alpha = 0.2, method = "gam") +
  geom_smooth(aes(y = youden_threshold), color = "#feee7d", linewidth = 1.5, alpha = 0.2, method = "gam") +
  labs(x = "Socio-economic index (SEI)", y = "Warning threshold") +
  scale_y_continuous(limits = c(0,400), breaks = seq(0,400,50)) +
  mytheme

# SEI-group summaries retain the original 0-1 equal-width grouping.
covid_warning$sei_group <- cut(covid_warning$sei, breaks = seq(0,1,by = 0.2), include.lowest = TRUE)
covidsy_warning$sei_group <- cut(covidsy_warning$sei, breaks = seq(0,1,by = 0.2), include.lowest = TRUE)

for (metric in c("false1","false2","f1_threshold","youden_threshold")) {
  p <- ggplot(covid_warning, aes(x = sei_group, y = .data[[metric]])) +
    geom_boxplot(fill = "#cb3e4d", alpha = 0.7, width = 0.5) +
    stat_summary(fun = mean, geom = "line", linewidth = 1, linetype = "dashed", aes(group = 1)) +
    stat_summary(fun.data = mean_cl_normal, geom = "point", size = 3, color = "#cb3e4d") +
    labs(x = "socio-economic index (SEI)", y = metric) +
    mytheme
  print(p)
}

for (metric in c("false1","false2","f1_threshold","youden_threshold")) {
  p <- ggplot(covidsy_warning, aes(x = sei_group, y = .data[[metric]])) +
    geom_boxplot(fill = "#cb3e4d", alpha = 0.7, width = 0.5) +
    stat_summary(fun = mean, geom = "line", linewidth = 1, linetype = "dashed", aes(group = 1)) +
    stat_summary(fun.data = mean_cl_normal, geom = "point", size = 3, color = "#cb3e4d") +
    labs(x = "socio-economic index (SEI)", y = metric) +
    mytheme
  print(p)
}

# Retain the original GAM checks, with a guard against insufficient city-level data.
for (metric in c("false1","false2","f1_threshold","youden_threshold")) {
  model_data <- covid_warning[is.finite(covid_warning[[metric]]) & is.finite(covid_warning$sei), , drop = FALSE]
  if (nrow(model_data) >= 10L && length(unique(model_data$sei)) > 3L) {
    model <- mgcv::gam(as.formula(paste(metric, "~ sei")), data = model_data)
    print(summary(model))
  }
}

for (metric in c("false1","false2","f1_threshold","youden_threshold")) {
  model_data <- covidsy_warning[is.finite(covidsy_warning[[metric]]) & is.finite(covidsy_warning$sei), , drop = FALSE]
  if (nrow(model_data) >= 10L && length(unique(model_data$sei)) > 3L) {
    model <- mgcv::gam(as.formula(paste(metric, "~ sei")), data = model_data)
    print(summary(model))
  }
}
