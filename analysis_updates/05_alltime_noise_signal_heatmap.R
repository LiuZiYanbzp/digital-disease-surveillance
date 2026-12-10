# Run 01_data_prepare.R and 04_hierarchical_cluster.R first.
# Prepare heatmap matrices using the city order in level_noise.
phase_data <- data[,c("CODE","date","cases","covid","sei")]
# Identify noise and signal within runs of at least 3 consecutive calendar days.
phase_data$date <- as.Date(phase_data$date)
noise_index <- rep(FALSE, nrow(phase_data))
signal_index <- rep(FALSE, nrow(phase_data))
min_consecutive_count <- 3
for (i in unique(phase_data$CODE[!is.na(phase_data$CODE)])) {
  index <- which(phase_data$CODE == i)
  index <- index[order(phase_data$date[index])]
  data_n <- phase_data[index, ]
  consecutive_noise <- 0
  consecutive_signal <- 0
  for (j in seq_len(nrow(data_n))) {
    if (j > 1) {
      if (is.na(data_n$date[j]) || is.na(data_n$date[j - 1]) ||
          as.integer(data_n$date[j] - data_n$date[j - 1]) != 1) {
        consecutive_noise <- 0
        consecutive_signal <- 0
      }
    }
    if (!is.na(data_n$date[j]) && !is.na(data_n$cases[j]) && data_n$cases[j] == 0) {
      consecutive_noise <- consecutive_noise + 1
    } else {
      consecutive_noise <- 0
    }
    if (!is.na(data_n$date[j]) && !is.na(data_n$cases[j]) && data_n$cases[j] > 0) {
      consecutive_signal <- consecutive_signal + 1
    } else {
      consecutive_signal <- 0
    }
    if (consecutive_noise >= min_consecutive_count) {
      noise_index[index[(j - min_consecutive_count + 1):j]] <- TRUE
    }
    if (consecutive_signal >= min_consecutive_count) {
      signal_index[index[(j - min_consecutive_count + 1):j]] <- TRUE
    }
  }
}
noise_data <- phase_data
signal_data <- phase_data

noise_data$covid[!noise_index] <- NA
signal_data$covid[!signal_index] <- NA
noise_data <- noise_data[order(noise_data$sei,noise_data$date,decreasing = F),]
signal_data <- signal_data[order(signal_data$sei,signal_data$date,decreasing = F),]
summary(noise_data)
summary(signal_data)
noise_data$covid <- log(noise_data$covid+0.1)
signal_data$covid <- log(signal_data$covid+0.1)
#noise_data$covid[is.na(noise_data$cases)] <- NA
#signal_data$covid[is.na(signal_data$cases)] <- NA

cluster_noise_data <- dcast(noise_data[,c(1,2,4)], CODE~date, value.var = "covid")
cluster_noise_data$CODE <- as.character(cluster_noise_data$CODE)
cluster_noise_data <- full_join(level_noise, cluster_noise_data, by = c("level_noise" = "CODE"))

rownames(cluster_noise_data) <- cluster_noise_data[,1]
cluster_noise_data <- cluster_noise_data[,-1]
# 保存 CODE 列
#codes <- rownames(cluster_noise_data)
#date <- colnames(cluster_noise_data)
# 移除 CODE 列
#mat_subset <- cluster_noise_data

# 对每一行进行标准化
#mat_scaled <- t(apply(mat_subset, 1, scale))

#colnames(mat_scaled) <- colnames(cluster_noise_data)
#cluster_noise_data <- mat_scaled
cluster_noise_data <- exp(cluster_noise_data)*100
cluster_noise_data <- log(cluster_noise_data)

library(zoo)

window_size <- 14
rolling_means <- t(apply(cluster_noise_data, 1, function(row) rollapply(row, width = window_size, FUN = mean, align = "right", fill = NA)))

colnames(rolling_means) <- colnames(cluster_noise_data)

rolling_means_noise <- rolling_means

cluster_signal_data <- dcast(signal_data[,c(1,2,4)], CODE~date, value.var = "covid")
cluster_signal_data$CODE <- as.character(cluster_signal_data$CODE)
cluster_signal_data <- full_join(level_noise, cluster_signal_data, by = c("level_noise" = "CODE"))

rownames(cluster_signal_data) <- cluster_signal_data[,1]
cluster_signal_data <- cluster_signal_data[,-1]

cluster_signal_data <- exp(cluster_signal_data)*100
cluster_signal_data <- log(cluster_signal_data)

window_size <- 2
rolling_means <- t(apply(cluster_signal_data, 1, function(row) rollapply(row, width = window_size, FUN = mean, align = "right", fill = NA)))

colnames(rolling_means) <- colnames(cluster_signal_data)

rolling_means_signal <- rolling_means
