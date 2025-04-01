library(pheatmap)
data$cases[is.na(data$cases)] <- 0
phase_data <- data[,c("CODE","date","cases","covid","sei")]
noise_data <- phase_data
signal_data <- phase_data

noise_data$covid[noise_data$cases>0] <- NA
signal_data$covid[signal_data$cases==0] <- NA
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

pheatmap(rolling_means,  #要绘制热图的矩阵
         color = colorRampPalette(c("#dae000", "#f8b62d", "#df7c13", "#e14a19", "#d33318"))(100), #热图色块颜色是从蓝到红分为100个等级
         #breaks = breaks,
         #display_numbers = dot_matrix,
         #border_color = color_matrix,  #热图中每个色块的边框颜色，NA表示无边框
         #scale = "row", #按行进行归一化，"column"表示按列，"none"表示不进行归一化
         cluster_rows = FALSE, #是否对行进行聚类
         cluster_cols = FALSE, #是否对列进行聚类
         legend = TRUE, #是否显示图例
         #legend_breaks = c(-2, -1, 0, 1, 2), #设置图例的断点
         #legend_labels = c("low","","heigh"), #设置图例断点处的标签
         show_rownames = FALSE, #是否显示行名
         show_colnames = FALSE, #是否显示列名
         na_col = "#fffff2",
         fontsize = 12 #字体大小，可以通过fontsize_row、fontsize_col参数分别设置行列名的字体大小
)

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

pheatmap(rolling_means,  #要绘制热图的矩阵
         color = colorRampPalette(c("#dae000", "#f8b62d", "#df7c13", "#e14a19", "#d33318"))(100), #热图色块颜色是从蓝到红分为100个等级
         #breaks = breaks,
         #display_numbers = dot_matrix,
         #border_color = color_matrix,  #热图中每个色块的边框颜色，NA表示无边框
         #scale = "row", #按行进行归一化，"column"表示按列，"none"表示不进行归一化
         cluster_rows = FALSE, #是否对行进行聚类
         cluster_cols = FALSE, #是否对列进行聚类
         legend = TRUE, #是否显示图例
         #legend_breaks = c(-2, -1, 0, 1, 2), #设置图例的断点
         #legend_labels = c("low","","heigh"), #设置图例断点处的标签
         show_rownames = FALSE, #是否显示行名
         show_colnames = FALSE, #是否显示列名
         na_col = "#fffff2",
         fontsize = 12 #字体大小，可以通过fontsize_row、fontsize_col参数分别设置行列名的字体大小
)
