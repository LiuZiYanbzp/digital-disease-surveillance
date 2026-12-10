######################################################################################
# Model performance comparison: AR, GFT and NAS
# Run after 07-arima.R, 07-gft.R and 07-nas.R have completed successfully.
# The three 07 scripts must use the same 1:21 lag structure and 30-day training window.
######################################################################################

source("D:/covid/data/analyse/code/01_data_prepare.R")

set.seed(1234)

C_lag <- 1:21
C_training <- 30L
sample_length <- 30L
num_samples <- 1000L
evaluation_start_date <- as.Date("2021-03-01")
evaluation_end_date <- as.Date("2022-09-30")

model_dirs <- c(
  AR = "D:/covid/data/figs/model/ar/incidence/covid/lag 21 -30",
  GFT = "D:/covid/data/figs/model/si/incidence/covid/lag 21 -30",
  NAS = "D:/covid/data/figs/model/nslag/incidence/covid/cutoff05/lag 21 -30"
)

output_dir <- "D:/covid/data/figs/update/08_model_comparison"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Use the SEI values produced by 01_data_prepare.R; do not rescale each model cohort separately.
sei_table <- as.data.frame(sei_values[,c("CODE","sei")])
sei_table$CODE <- as.character(sei_table$CODE)
sei_table$sei <- as.numeric(sei_table$sei)
sei_table <- sei_table[!is.na(sei_table$CODE) & nzchar(trimws(sei_table$CODE)) &
                         is.finite(sei_table$sei), , drop = FALSE]
if (anyDuplicated(sei_table$CODE)) {
  stop("sei_values contains duplicated CODE values; resolve these before model comparison.")
}

city_code <- sort(unique(as.character(data$CODE[
  !is.na(data$CODE) & nzchar(trimws(as.character(data$CODE)))
])))

prediction_file <- function(model, code) {
  file.path(model_dirs[[model]], paste("predict_", code, "_covid.csv"))
}

file_audit <- data.frame(CODE = city_code, stringsAsFactors = FALSE)
for (model in names(model_dirs)) {
  file_audit[[paste0("has_",model)]] <- vapply(city_code, function(code) {
    file.exists(prediction_file(model, code))
  }, logical(1))
}
file_audit$has_SEI <- file_audit$CODE %in% sei_table$CODE
file_audit$included <- rowSums(file_audit[,paste0("has_",names(model_dirs)),drop = FALSE]) == length(model_dirs) &
  file_audit$has_SEI
write.csv(file_audit, file = file.path(output_dir,"08_city_file_audit.csv"), row.names = FALSE)

city_code <- file_audit$CODE[file_audit$included]
if (length(city_code) == 0L) {
  stop("No cities have prediction files for all three models and a matching SEI value.")
}

read_prediction <- function(model, code) {
  file <- prediction_file(model, code)
  if (!file.exists(file)) return(NULL)
  temp <- read.csv(file, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("cases","predict","date")
  if (!all(required %in% names(temp))) {
    stop("Prediction file has an unexpected structure: ", file)
  }
  temp$date <- as.Date(temp$date)
  temp$cases <- as.numeric(temp$cases)
  temp$predict <- as.numeric(temp$predict)
  temp <- temp[!is.na(temp$date), c("date","cases","predict"), drop = FALSE]
  if (anyDuplicated(temp$date)) {
    stop("Duplicated dates in prediction file: ", file)
  }
  names(temp)[2:3] <- c(paste0("cases_",model),paste0("predict_",model))
  temp
}

safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(x) < 2L || length(unique(x)) < 2L || length(unique(y)) < 2L) {
    return(NA_real_)
  }
  suppressWarnings(stats::cor(x, y, method = "pearson"))
}

cor_results <- list()
for (i in seq_along(city_code)) {
  print(i)
  code <- city_code[i]

  prediction_list <- lapply(names(model_dirs), function(model) read_prediction(model, code))
  names(prediction_list) <- names(model_dirs)
  common <- Reduce(function(x, y) merge(x, y, by = "date", all = FALSE), prediction_list)
  common <- common[order(common$date), , drop = FALSE]

  cases_columns <- paste0("cases_",names(model_dirs))
  prediction_columns <- paste0("predict_",names(model_dirs))
  cases_matrix <- as.matrix(common[,cases_columns,drop = FALSE])
  if (nrow(common) > 0L) {
    cases_difference <- apply(cases_matrix, 1, function(x) max(x,na.rm = TRUE) - min(x,na.rm = TRUE))
    if (any(is.finite(cases_difference) & cases_difference > 1e-8)) {
      stop("Observed case series differ across model prediction files for CODE ",code,
           ". The models must be evaluated against the same outcome series.")
    }
  }

  common$cases <- common[[cases_columns[1]]]
  common <- common[common$date > evaluation_start_date &
                     common$date <= evaluation_end_date, , drop = FALSE]
  complete_rows <- is.finite(common$cases) &
    rowSums(!is.finite(as.matrix(common[,prediction_columns,drop = FALSE]))) == 0L
  common <- common[complete_rows, , drop = FALSE]
  n_eval <- nrow(common)

  sampled_correlations <- matrix(NA_real_, nrow = num_samples,
                                 ncol = length(model_dirs),
                                 dimnames = list(NULL,names(model_dirs)))
  if (n_eval >= sample_length) {
    for (j in seq_len(num_samples)) {
      sample_indices <- sample.int(n_eval, sample_length, replace = FALSE)
      sub_sample <- common[sample_indices, , drop = FALSE]
      for (model in names(model_dirs)) {
        sampled_correlations[j,model] <- safe_cor(
          sub_sample$cases, sub_sample[[paste0("predict_",model)]]
        )
      }
    }
  }

  for (model in names(model_dirs)) {
    all_cor <- sampled_correlations[,model]
    all_cor <- all_cor[is.finite(all_cor)]
    positive_cor <- all_cor[all_cor > 0]
    cor_results[[length(cor_results) + 1L]] <- data.frame(
      CODE = code,
      model = model,
      cor_median = if (length(positive_cor)) median(positive_cor) else NA_real_,
      cor_mean = if (length(positive_cor)) mean(positive_cor) else NA_real_,
      cor_all_median = if (length(all_cor)) median(all_cor) else NA_real_,
      cor_all_mean = if (length(all_cor)) mean(all_cor) else NA_real_,
      n_valid = length(all_cor),
      n_positive = length(positive_cor),
      n_eval = n_eval,
      stringsAsFactors = FALSE
    )
  }
}

cor_long <- bind_rows(cor_results)
cor_long <- inner_join(cor_long, sei_table, by = "CODE")

# Define the three SEI groups once, using the same common city cohort for all models.
sei_breaks <- seq(min(cor_long$sei,na.rm = TRUE), max(cor_long$sei,na.rm = TRUE), length.out = 4)
if (length(unique(cor_long$sei)) < 3L || any(!is.finite(sei_breaks)) || any(diff(sei_breaks) <= 0)) {
  stop("Insufficient SEI variation to form three SEI groups.")
}
cor_long$sei_group <- cut(cor_long$sei, breaks = sei_breaks,
                          labels = c("low","middle","high"), include.lowest = TRUE)
cor_long$sei_group <- factor(cor_long$sei_group,
                             levels = c("low","middle","high"), ordered = TRUE)

write.csv(cor_long, file = file.path(output_dir,"08_city_level_correlation_long.csv"), row.names = FALSE)

cor_wide <- pivot_wider(
  data = cor_long,
  id_cols = c(CODE,sei,sei_group),
  names_from = model,
  values_from = c(cor_median,cor_mean,cor_all_median,cor_all_mean,n_valid,n_positive,n_eval),
  names_glue = "{model}_{.value}"
)
write.csv(cor_wide, file = file.path(output_dir,"08_city_level_correlation_wide.csv"), row.names = FALSE)

# Main SEI gradient: retain the original positive-only Pearson r as the primary display.
model_colours <- c(AR = "#e78ac3", GFT = "#6baed6", NAS = "#cb3e4d")
p_sei <- ggplot(cor_long, aes(x = sei, y = cor_mean, colour = model)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_smooth(method = "lm", alpha = 0.12, linewidth = 1.3) +
  scale_colour_manual(values = model_colours) +
  labs(x = "Socio-economic index (SEI)", y = "Positive-only Pearson r", colour = "Model") +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
print(p_sei)
ggsave(file.path(output_dir,"Fig_model_correlation_by_SEI.pdf"), p_sei, width = 7, height = 6)
ggsave(file.path(output_dir,"Fig_model_correlation_by_SEI.png"), p_sei, width = 7, height = 6, dpi = 300)

# Compare correlation distributions across the three SEI groups within each model.
my_comparisons <- list(c("low","middle"),c("low","high"),c("middle","high"))
p_group <- ggplot(cor_long, aes(x = sei_group, y = cor_median, fill = sei_group)) +
  geom_boxplot(width = 0.58, alpha = 0.75, outlier.shape = NA) +
  geom_jitter(width = 0.10, size = 1.8, alpha = 0.65) +
  facet_wrap(~model, nrow = 1) +
  ggpubr::stat_compare_means(comparisons = my_comparisons, method = "t.test",
                             p.adjust.method = "holm", label = "p.format", size = 3.5) +
  labs(x = "SEI level", y = "Positive-only Pearson r") +
  mytheme
print(p_group)
ggsave(file.path(output_dir,"Fig_model_correlation_by_SEI_group.pdf"), p_group, width = 10, height = 5)
ggsave(file.path(output_dir,"Fig_model_correlation_by_SEI_group.png"), p_group, width = 10, height = 5, dpi = 300)

# Paired model comparisons: the same cities contribute to both models within each SEI group.
paired_wilcox <- function(data, comparator) {
  rows <- lapply(levels(data$sei_group), function(group) {
    temp <- data[data$sei_group == group, , drop = FALSE]
    x <- temp$NAS_cor_median
    y <- temp[[paste0(comparator,"_cor_median")]]
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]
    y <- y[ok]
    p_value <- NA_real_
    if (length(x) >= 2L && any(abs(x - y) > 0)) {
      p_value <- tryCatch(
        stats::wilcox.test(x, y, paired = TRUE, alternative = "greater", exact = FALSE)$p.value,
        error = function(e) NA_real_
      )
    }
    data.frame(
      comparison = paste("NAS_vs",comparator,sep = "_"),
      sei_group = group,
      n_pairs = length(x),
      median_NAS = if (length(x)) median(x) else NA_real_,
      median_comparator = if (length(y)) median(y) else NA_real_,
      median_paired_difference = if (length(x)) median(x-y) else NA_real_,
      p_value = p_value,
      stringsAsFactors = FALSE
    )
  })
  out <- bind_rows(rows)
  out$p_adjusted <- p.adjust(out$p_value, method = "holm")
  out
}

paired_tests <- bind_rows(
  paired_wilcox(cor_wide, "GFT"),
  paired_wilcox(cor_wide, "AR")
)
write.csv(paired_tests, file = file.path(output_dir,"08_paired_model_comparison_tests.csv"), row.names = FALSE)

plot_pair_comparison <- function(data, comparator) {
  comparator_values <- data[[paste0(comparator,"_cor_median")]]
  plot_data <- data.frame(
    CODE = data$CODE,
    sei_group = data$sei_group,
    comparator = comparator_values,
    NAS = data$NAS_cor_median,
    stringsAsFactors = FALSE
  )
  plot_data <- pivot_longer(plot_data, cols = c("comparator","NAS"),
                            names_to = "model", values_to = "correlation")
  plot_data <- plot_data[is.finite(plot_data$correlation), , drop = FALSE]
  plot_data$model <- factor(plot_data$model, levels = c("comparator","NAS"),
                            labels = c(comparator,"NAS"))
  fill_values <- c("#6baed6","#cb3e4d")
  names(fill_values) <- c(comparator,"NAS")
  ggplot(plot_data, aes(x = sei_group, y = correlation, fill = model)) +
    geom_violin(trim = TRUE, alpha = 0.35,
                position = position_dodge(width = 0.82)) +
    geom_boxplot(width = 0.12, outlier.shape = NA,
                 position = position_dodge(width = 0.82)) +
    scale_fill_manual(values = fill_values, breaks = c(comparator,"NAS")) +
    labs(x = "SEI level", y = "Positive-only Pearson r", fill = "Model",
         title = paste("NAS versus",comparator)) +
    mytheme
}

p_nas_gft <- plot_pair_comparison(cor_wide, "GFT")
print(p_nas_gft)
ggsave(file.path(output_dir,"Fig_NAS_vs_GFT_by_SEI.pdf"), p_nas_gft, width = 7, height = 6)
ggsave(file.path(output_dir,"Fig_NAS_vs_GFT_by_SEI.png"), p_nas_gft, width = 7, height = 6, dpi = 300)

p_nas_ar <- plot_pair_comparison(cor_wide, "AR")
print(p_nas_ar)
ggsave(file.path(output_dir,"Fig_NAS_vs_AR_by_SEI.pdf"), p_nas_ar, width = 7, height = 6)
ggsave(file.path(output_dir,"Fig_NAS_vs_AR_by_SEI.png"), p_nas_ar, width = 7, height = 6, dpi = 300)

# City-level performance ratios retain the original interpretation: values > 1 favour NAS.
plot_ratio <- function(data, comparator) {
  denominator <- data[[paste0(comparator,"_cor_median")]]
  ratio_data <- data.frame(
    CODE = data$CODE,
    sei = data$sei,
    ratio = data$NAS_cor_median / denominator,
    stringsAsFactors = FALSE
  )
  ratio_data <- ratio_data[is.finite(ratio_data$ratio) & denominator > 0, , drop = FALSE]
  p <- ggplot(ratio_data, aes(x = sei, y = ratio,
                              color = ifelse(ratio > 1,"NAS higher", "Comparator higher"))) +
    geom_point(size = 3.5, alpha = 0.65) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "grey", linewidth = 1) +
    geom_vline(xintercept = 0.67, linetype = "dashed", color = "grey", linewidth = 1) +
    scale_color_manual(values = c("NAS higher" = "#ec1c24",
                                  "Comparator higher" = "#0066b2")) +
    labs(x = "Socio-economic index (SEI)",
         y = paste("NAS /",comparator,"positive-only Pearson r"), color = NULL) +
    mytheme
  p
}

p_ratio_gft <- plot_ratio(cor_wide, "GFT")
print(p_ratio_gft)
ggsave(file.path(output_dir,"Fig_NAS_GFT_ratio_by_SEI.pdf"), p_ratio_gft, width = 7, height = 6)
ggsave(file.path(output_dir,"Fig_NAS_GFT_ratio_by_SEI.png"), p_ratio_gft, width = 7, height = 6, dpi = 300)

p_ratio_ar <- plot_ratio(cor_wide, "AR")
print(p_ratio_ar)
ggsave(file.path(output_dir,"Fig_NAS_AR_ratio_by_SEI.pdf"), p_ratio_ar, width = 7, height = 6)
ggsave(file.path(output_dir,"Fig_NAS_AR_ratio_by_SEI.png"), p_ratio_ar, width = 7, height = 6, dpi = 300)

# Bring the RMSE, MAE and out-of-sample R-squared calculated by the 07 scripts into one matched table.
read_accuracy <- function(model) {
  file <- file.path(model_dirs[[model]],"accuracy_table.csv")
  if (!file.exists(file)) stop("Missing 07 performance table: ",file)
  temp <- read.csv(file, header = TRUE, stringsAsFactors = FALSE)
  required <- c("CODE","RMSE","MAE","Rsq")
  if (!all(required %in% names(temp))) stop("Unexpected accuracy_table.csv structure: ",file)
  temp$CODE <- as.character(temp$CODE)
  names(temp)[match(c("RMSE","MAE","Rsq"),names(temp))] <- paste0(model,"_",c("RMSE","MAE","Rsq"))
  temp[,c("CODE",paste0(model,"_",c("RMSE","MAE","Rsq"))),drop = FALSE]
}

accuracy_list <- lapply(names(model_dirs), read_accuracy)
accuracy_table <- Reduce(function(x,y) inner_join(x,y,by = "CODE"), accuracy_list)
accuracy_table <- inner_join(accuracy_table, sei_table, by = "CODE")
accuracy_table <- accuracy_table[accuracy_table$CODE %in% city_code, , drop = FALSE]
write.csv(accuracy_table, file = file.path(output_dir,"08_model_accuracy_by_city.csv"), row.names = FALSE)

accuracy_long <- bind_rows(
  transmute(accuracy_table, CODE, sei, model = "AR", RMSE = AR_RMSE, MAE = AR_MAE, Rsq = AR_Rsq),
  transmute(accuracy_table, CODE, sei, model = "GFT", RMSE = GFT_RMSE, MAE = GFT_MAE, Rsq = GFT_Rsq),
  transmute(accuracy_table, CODE, sei, model = "NAS", RMSE = NAS_RMSE, MAE = NAS_MAE, Rsq = NAS_Rsq)
) %>%
  pivot_longer(cols = c("RMSE","MAE","Rsq"), names_to = "metric", values_to = "value")

accuracy_summary <- accuracy_long %>%
  group_by(model,metric) %>%
  summarise(n = sum(is.finite(value)),
            mean = if (any(is.finite(value))) mean(value,na.rm = TRUE) else NA_real_,
            median = if (any(is.finite(value))) median(value,na.rm = TRUE) else NA_real_,
            sd = if (sum(is.finite(value)) > 1L) sd(value,na.rm = TRUE) else NA_real_,
            .groups = "drop")
write.csv(accuracy_summary, file = file.path(output_dir,"08_model_accuracy_summary.csv"), row.names = FALSE)

p_accuracy <- ggplot(accuracy_long, aes(x = model, y = value, fill = model)) +
  geom_boxplot(width = 0.62, outlier.shape = NA, alpha = 0.75) +
  geom_jitter(width = 0.12, size = 1.5, alpha = 0.45) +
  facet_wrap(~metric, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = model_colours) +
  labs(x = "Model", y = "Performance metric") +
  mytheme
print(p_accuracy)
ggsave(file.path(output_dir,"Fig_model_accuracy_metrics.pdf"), p_accuracy, width = 10, height = 5)
ggsave(file.path(output_dir,"Fig_model_accuracy_metrics.png"), p_accuracy, width = 10, height = 5, dpi = 300)

######################################################################################
# End of model comparison
######################################################################################
