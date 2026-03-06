# 设置CRAN镜像
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))

# 简化包安装 - 只安装最基础的数据处理包
install_basic_packages <- function() {
  # 只安装最基础、最稳定的包
  base_packages <- c("dplyr", "readr", "stringr", "ggplot2")
  
  for (pkg in base_packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      cat("安装基础包:", pkg, "\n")
      install.packages(pkg, dependencies = FALSE)  # 不安装依赖，避免问题
    }
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    cat("✅ 已加载:", pkg, "\n")
  }
}

# 安装基础包
cat("安装基础数据处理包...\n")
install_basic_packages()
cat("包加载完成！\n")

# ============================================================================
# 核心函数：PQN（概率商归一化）实现
# ============================================================================

# 1. 读取峰表数据（增强版，处理高强度代谢物）
read_peak_data_enhanced <- function(peak_path) {
  cat("正在读取峰表数据...\n")
  
  # 读取CSV文件，不设置列名（因为第一行是特征名，不是列名）
  peak_data <- read.csv(peak_path, header = FALSE, stringsAsFactors = FALSE, check.names = FALSE)
  
  # 检查数据维度
  cat("原始数据维度:", dim(peak_data), "\n")
  
  # 提取特征名（第一行，从第二列开始）
  feature_names <- as.character(peak_data[1, 2:ncol(peak_data)])
  cat("特征名示例:", head(feature_names), "\n")
  cat("特征数量:", length(feature_names), "\n")
  
  # 提取样本名（第一列，从第二行开始）
  sample_names <- as.character(peak_data[-1, 1])  # 跳过第一行
  cat("样本名示例:", head(sample_names), "\n")
  cat("样本数量:", length(sample_names), "\n")
  
  # 提取数值数据（从第二行第二列开始）
  data_values <- peak_data[-1, 2:ncol(peak_data)]  # 跳过第一行和第一列
  
  # 转换为数值矩阵
  data_matrix <- as.matrix(data_values)
  mode(data_matrix) <- "numeric"
  
  # 处理缺失值和负值
  data_matrix[is.na(data_matrix)] <- 0
  data_matrix[data_matrix < 0] <- 0
  
  # 设置行名为样本名，列名为特征名
  rownames(data_matrix) <- sample_names
  colnames(data_matrix) <- feature_names
  
  # 数据质量检查
  cat("处理后的数据维度:", dim(data_matrix), "\n")
  cat("样本数量:", nrow(data_matrix), "\n")
  cat("代谢物数量:", ncol(data_matrix), "\n")
  
  # 强度分布统计
  intensity_stats <- summary(as.vector(data_matrix))
  cat("强度分布统计:\n")
  cat("  最小值:", intensity_stats["Min."], "\n")
  cat("  第一分位数:", intensity_stats["1st Qu."], "\n")
  cat("  中位数:", intensity_stats["Median"], "\n")
  cat("  均值:", intensity_stats["Mean"], "\n")
  cat("  第三分位数:", intensity_stats["3rd Qu."], "\n")
  cat("  最大值:", intensity_stats["Max."], "\n")
  
  # 检查高强度代谢物
  high_intensity_features <- which(apply(data_matrix, 2, max) > 1e4)  # E4级别
  if (length(high_intensity_features) > 0) {
    cat("发现", length(high_intensity_features), "个高强度代谢物（>10,000）\n")
    cat("最高强度:", max(data_matrix), "\n")
  }
  
  return(data_matrix)
}

# 2. PQN归一化核心函数
perform_pqn_normalization <- function(peak_data, qc_samples = NULL, reference_sample = "median") {
  cat("执行PQN（概率商归一化）...\n")
  
  # 数据预处理：对数变换以改善分布
  cat("数据预处理：对数变换...\n")
  # 避免对0取对数，添加一个小值
  min_positive <- min(peak_data[peak_data > 0], na.rm = TRUE)
  offset <- min_positive / 10
  log_data <- log10(peak_data + offset)
  
  # 确定参考样本
  if (is.null(qc_samples)) {
    cat("使用所有样本计算参考谱...\n")
    if (reference_sample == "median") {
      # 使用中位数样本作为参考
      reference_profile <- apply(log_data, 1, median, na.rm = TRUE)
    } else if (reference_sample == "mean") {
      # 使用均值作为参考
      reference_profile <- apply(log_data, 1, mean, na.rm = TRUE)
    } else {
      # 使用指定样本作为参考
      reference_profile <- log_data[, reference_sample]
    }
  } else {
    cat("使用QC样本计算参考谱...\n")
    if (length(qc_samples) == 1) {
      reference_profile <- log_data[, qc_samples]
    } else {
      reference_profile <- apply(log_data[, qc_samples], 1, median, na.rm = TRUE)
    }
  }
  
  # 计算每个样本的稀释因子（概率商）
  cat("计算稀释因子...\n")
  dilution_factors <- apply(log_data, 2, function(sample) {
    # 计算样本与参考的商
    ratios <- sample / reference_profile
    # 使用中位数作为稀释因子（排除异常值）
    median(ratios, na.rm = TRUE)
  })
  
  cat("稀释因子范围:", round(range(dilution_factors, na.rm = TRUE), 3), "\n")
  cat("稀释因子中位数:", round(median(dilution_factors, na.rm = TRUE), 3), "\n")
  
  # 应用归一化
  cat("应用PQN归一化...\n")
  normalized_log_data <- sweep(log_data, 2, dilution_factors, "-")
  
  # 转换回原始尺度
  normalized_data <- 10^normalized_log_data - offset
  # 确保非负值
  normalized_data[normalized_data < 0] <- 0
  
  # 检查归一化效果
  original_median <- apply(peak_data, 2, median, na.rm = TRUE)
  normalized_median <- apply(normalized_data, 2, median, na.rm = TRUE)
  
  cat("归一化前后中位数比较:\n")
  cat("原始数据中位数范围:", round(range(original_median, na.rm = TRUE), 2), "\n")
  cat("归一化后中位数范围:", round(range(normalized_median, na.rm = TRUE), 2), "\n")
  
  return(list(
    normalized_data = normalized_data,
    dilution_factors = dilution_factors,
    reference_profile = reference_profile
  ))
}

# 3. 增强的质量评估函数
calculate_pqn_metrics <- function(original, normalized, qc_columns = NULL) {
  cat("计算PQN归一化质量指标...\n")
  
  metrics <- list()
  
  # 如果没有指定QC列，使用所有样本
  if (is.null(qc_columns)) {
    qc_columns <- 1:ncol(original)
  }
  
  # 计算总体CV改善
  original_cv <- apply(original[, qc_columns], 1, function(x) {
    x_clean <- x[x > 0 & !is.na(x)]
    if (length(x_clean) > 2) sd(x_clean)/mean(x_clean) else NA
  })
  
  normalized_cv <- apply(normalized[, qc_columns], 1, function(x) {
    x_clean <- x[x > 0 & !is.na(x)]
    if (length(x_clean) > 2) sd(x_clean)/mean(x_clean) else NA
  })
  
  # 移除NA值
  original_cv_clean <- original_cv[!is.na(original_cv)]
  normalized_cv_clean <- normalized_cv[!is.na(normalized_cv)]
  
  if (length(original_cv_clean) > 0 && length(normalized_cv_clean) > 0) {
    metrics$original_median_cv <- median(original_cv_clean)
    metrics$normalized_median_cv <- median(normalized_cv_clean)
    metrics$cv_improvement <- metrics$original_median_cv - metrics$normalized_median_cv
    
    if (metrics$original_median_cv > 0) {
      metrics$improvement_percent <- (metrics$cv_improvement / metrics$original_median_cv) * 100
    } else {
      metrics$improvement_percent <- 0
    }
    
    # 计算改善的代谢物比例
    improved <- sum(normalized_cv_clean < original_cv_clean, na.rm = TRUE)
    total <- min(length(original_cv_clean), length(normalized_cv_clean))
    metrics$improved_ratio <- improved / total * 100
  }
  
  # 计算中位数对齐程度
  original_medians <- apply(original[, qc_columns], 2, median, na.rm = TRUE)
  normalized_medians <- apply(normalized[, qc_columns], 2, median, na.rm = TRUE)
  
  metrics$original_median_cv_across_samples <- sd(original_medians, na.rm = TRUE) / mean(original_medians, na.rm = TRUE)
  metrics$normalized_median_cv_across_samples <- sd(normalized_medians, na.rm = TRUE) / mean(normalized_medians, na.rm = TRUE)
  
  cat("质量评估完成:\n")
  cat("CV改善:", round(metrics$cv_improvement, 3), "(", round(metrics$improvement_percent, 1), "%)\n")
  cat("改善的代谢物比例:", round(metrics$improved_ratio, 1), "%\n")
  cat("样本间中位数CV改善:", 
      round(metrics$original_median_cv_across_samples, 3), "->", 
      round(metrics$normalized_median_cv_across_samples, 3), "\n")
  
  return(metrics)
}

# 4. 增强的可视化函数
create_pqn_visualizations <- function(original, normalized, pqn_results, output_dir) {
  cat("创建PQN归一化可视化...\n")
  
  # 创建输出目录
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # 1. 稀释因子分布图
  png(file.path(output_dir, "pqn_dilution_factors.png"), width = 800, height = 600)
  par(mfrow = c(1, 2))
  
  hist(pqn_results$dilution_factors, breaks = 30, 
       main = "PQN稀释因子分布", xlab = "稀释因子", 
       col = "lightblue", border = "black")
  abline(v = 1, col = "red", lwd = 2, lty = 2)
  
  # 稀释因子与样本顺序的关系
  plot(1:length(pqn_results$dilution_factors), pqn_results$dilution_factors,
       xlab = "样本顺序", ylab = "稀释因子", pch = 19, col = "blue",
       main = "稀释因子随样本顺序变化")
  abline(h = 1, col = "red", lty = 2)
  dev.off()
  
  # 2. 中位数分布比较
  png(file.path(output_dir, "pqn_median_comparison.png"), width = 1000, height = 600)
  par(mfrow = c(1, 2))
  
  original_medians <- apply(original, 2, median, na.rm = TRUE)
  normalized_medians <- apply(normalized, 2, median, na.rm = TRUE)
  
  boxplot(list(Original = original_medians, Normalized = normalized_medians),
          main = "样本中位数分布比较", ylab = "中位数强度", col = c("lightblue", "lightgreen"))
  
  # 中位数相关性
  plot(original_medians, normalized_medians, pch = 19, cex = 0.6,
       xlab = "原始中位数", ylab = "归一化后中位数",
       main = "中位数相关性")
  abline(0, 1, col = "red", lty = 2)
  dev.off()
  
  # 3. CV改善分布
  png(file.path(output_dir, "pqn_cv_improvement.png"), width = 800, height = 600)
  
  # 计算每个代谢物的CV改善
  cv_improvements <- sapply(1:nrow(original), function(i) {
    original_cv <- sd(original[i, ], na.rm = TRUE) / mean(original[i, ], na.rm = TRUE)
    normalized_cv <- sd(normalized[i, ], na.rm = TRUE) / mean(normalized[i, ], na.rm = TRUE)
    if (!is.na(original_cv) && !is.na(normalized_cv)) {
      return(original_cv - normalized_cv)
    } else {
      return(NA)
    }
  })
  
  cv_improvements <- cv_improvements[!is.na(cv_improvements)]
  
  hist(cv_improvements, breaks = 50, main = "CV改善分布", 
       xlab = "CV改善值（原始 - 归一化后）", col = "lightgreen", border = "black")
  abline(v = 0, col = "red", lwd = 2)
  dev.off()
  
  # 4. 高强度代谢物处理效果
  png(file.path(output_dir, "pqn_high_intensity_features.png"), width = 1000, height = 600)
  par(mfrow = c(1, 2))
  
  # 找出最高强度的10个代谢物
  max_intensities <- apply(original, 1, max, na.rm = TRUE)
  top_features <- order(max_intensities, decreasing = TRUE)[1:min(10, nrow(original))]
  
  # 绘制最高强度代谢物的归一化效果
  plot(1, type = "n", xlim = c(1, ncol(original)), ylim = range(original[top_features, ], na.rm = TRUE),
       xlab = "样本", ylab = "强度", main = "高强度代谢物（原始）", log = "y")
  for (i in 1:length(top_features)) {
    lines(1:ncol(original), original[top_features[i], ], col = i, lwd = 2)
  }
  
  plot(1, type = "n", xlim = c(1, ncol(original)), ylim = range(normalized[top_features, ], na.rm = TRUE),
       xlab = "样本", ylab = "强度", main = "高强度代谢物（PQN归一化后）", log = "y")
  for (i in 1:length(top_features)) {
    lines(1:ncol(original), normalized[top_features[i], ], col = i, lwd = 2)
  }
  dev.off()
  
  cat("可视化图已保存至:", output_dir, "\n")
}

# 5. 生成详细的PQN报告
generate_pqn_report <- function(results, metrics, output_dir) {
  report_content <- c(
    "=== PQN（概率商归一化）分析报告 ===",
    paste("生成时间:", Sys.time()),
    paste("数据维度: 原始", nrow(results$original_data), "个特征,", 
          ncol(results$original_data), "个样本"),
    paste("归一化后维度:", nrow(results$normalized_data), "个特征"),
    "",
    "=== PQN参数 ===",
    paste("参考样本类型:", ifelse(is.null(results$qc_samples), "所有样本中位数", "QC样本")),
    paste("稀释因子范围:", round(min(results$dilution_factors), 3), "-", 
          round(max(results$dilution_factors), 3)),
    paste("稀释因子中位数:", round(median(results$dilution_factors), 3)),
    "",
    "=== 归一化效果评估 ==="
  )
  
  if (!is.null(metrics$cv_improvement)) {
    report_content <- c(report_content,
      paste("中位数CV改善:", round(metrics$cv_improvement, 3)),
      paste("改善百分比:", round(metrics$improvement_percent, 1), "%"),
      paste("改善的代谢物比例:", round(metrics$improved_ratio, 1), "%"),
      paste("样本间中位数CV: 原始", round(metrics$original_median_cv_across_samples, 3), 
            "-> 归一化后", round(metrics$normalized_median_cv_across_samples, 3))
    )
  }
  
  # 高强度代谢物统计
  high_intensity_count <- sum(apply(results$original_data, 1, max) > 1e4)
  report_content <- c(report_content, "",
    "=== 高强度代谢物处理 ===",
    paste("高强度代谢物数量（>10,000）:", high_intensity_count),
    paste("最高强度值:", round(max(results$original_data), 2))
  )
  
  # 写入报告文件
  writeLines(report_content, file.path(output_dir, "pqn_normalization_report.txt"))
  
  # 保存归一化后的数据
  write.csv(results$normalized_data, file.path(output_dir, "pqn_normalized_data.csv"), row.names = TRUE)
  
  # 保存PQN参数
  pqn_params <- data.frame(
    Sample = colnames(results$original_data),
    Dilution_Factor = results$dilution_factors
  )
  write.csv(pqn_params, file.path(output_dir, "pqn_parameters.csv"), row.names = FALSE)
  
  cat("PQN报告已生成:", output_dir, "\n")
}

# ============================================================================
# 主函数：完整的PQN归一化流程
# ============================================================================

pqn_normalization_pipeline <- function(
    peak_path, 
    output_dir,
    qc_samples = snakemake@params$qc_samples,           # QC样本的列索引或名称
    reference_type = snakemake@params$reference_type,    # "median"或"mean"或具体样本索引
    intensity_threshold = snakemake@params$intensity_threshold     # 高强度阈值
) {
  
  cat("开始PQN归一化分析...\n")
  cat("输入文件:", peak_path, "\n")
  cat("输出目录:", output_dir, "\n")
  cat("高强度阈值:", intensity_threshold, "\n")
  
  # 创建输出目录
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    cat("创建输出目录\n")
  }
  
  # 1. 读取数据
  peak_data <- read_peak_data_enhanced(peak_path)
  
  # 保存原始数据
  original_data <- peak_data
  
  # 2. 执行PQN归一化
  cat("执行PQN归一化...\n")
  pqn_results <- perform_pqn_normalization(peak_data, qc_samples, reference_type)
  
  # 3. 计算质量指标
  quality_metrics <- calculate_pqn_metrics(original_data, pqn_results$normalized_data, qc_samples)
  
  # 4. 创建可视化
  create_pqn_visualizations(original_data, pqn_results$normalized_data, pqn_results, output_dir)
  
  # 5. 生成报告
  results <- list(
    original_data = original_data,
    normalized_data = pqn_results$normalized_data,
    dilution_factors = pqn_results$dilution_factors,
    reference_profile = pqn_results$reference_profile,
    qc_samples = qc_samples,
    quality_metrics = quality_metrics
  )
  
  generate_pqn_report(results, quality_metrics, output_dir)
  
  cat("\n", paste(rep("=", 50), collapse = ""), "\n", sep = "")
  cat("✅ PQN归一化完成！\n")
  cat("输出文件位置:", output_dir, "\n")
  
  if (!is.null(quality_metrics$improvement_percent)) {
    cat("归一化效果: CV改善了", round(quality_metrics$improvement_percent, 1), "%\n")
    cat("改善的代谢物比例:", round(quality_metrics$improved_ratio, 1), "%\n")
  }
  
  # 高强度代谢物处理总结
  high_intensity_count <- sum(apply(original_data, 1, max) > intensity_threshold)
  cat("高强度代谢物处理: 成功处理", high_intensity_count, "个代谢物\n")
  cat(paste(rep("=", 50), collapse = ""), "\n", sep = "")
  
  return(results)
}

# ============================================================================
# 使用示例
# ============================================================================

# 示例1: 基本PQN归一化（使用所有样本的中位数作为参考）
result1 <- pqn_normalization_pipeline(
  peak_path = file.path(snakemake@input$normalisation_file, "imputed_data_自定义QRILC.csv"),
  output_dir = snakemake@output$normalisation_result_file
)

# 示例2: 使用QC样本作为参考（如果有QC样本）
# 假设QC样本的名称包含"QC"或"Pool"
result2 <- pqn_normalization_pipeline(
  peak_path = file.path(snakemake@input$normalisation_file, "imputed_data_自定义QRILC.csv"),
  output_dir = file.path(snakemake@input$normalisation_file, "pqn_qc"),  # 去掉多余的斜杠
  qc_samples = snakemake@params$qc_samples,  # 直接传递 NULL
  reference_type = snakemake@params$reference_type,
  intensity_threshold = snakemake@params$intensity_threshold
)

# 示例3: 使用均值作为参考
result3 <- pqn_normalization_pipeline(
  peak_path = file.path(snakemake@input$normalisation_file, "imputed_data_自定义QRILC.csv"),
  output_dir = file.path(snakemake@output$normalisation_result_file, "/pqn_mean"),
  reference_type = "mean"
)

# 结果比较
cat("PQN归一化结果比较:\n")
cat("基本PQN - CV改善:", round(result1$quality_metrics$improvement_percent, 1), "%\n")
if (!is.null(result2$quality_metrics$improvement_percent)) {
  cat("QC参考PQN - CV改善:", round(result2$quality_metrics$improvement_percent, 1), "%\n")
}
cat("均值参考PQN - CV改善:", round(result3$quality_metrics$improvement_percent, 1), "%\n")

# 高强度代谢物处理效果检查
high_intensity_original <- apply(result1$original_data, 1, max) > 1e4
if (sum(high_intensity_original) > 0) {
  cat("高强度代谢物处理效果:\n")
  for (i in which(high_intensity_original)[1:min(3, sum(high_intensity_original))]) {
    original_cv <- sd(result1$original_data[i, ]) / mean(result1$original_data[i, ])
    normalized_cv <- sd(result1$normalized_data[i, ]) / mean(result1$normalized_data[i, ])
    cat("特征", rownames(result1$original_data)[i], ": CV从", round(original_cv, 3), 
        "改善到", round(normalized_cv, 3), "\n")
  }
}

cat("分析完成！所有结果已保存到输出目录。\n")
# ==================== 创建完成标记 ====================
cat("创建完成标记文件...\n")

# 使用 Snakemake 的输出路径
base_dir <- snakemake@output$normalisation_result_file
complete_file <- snakemake@output$complete_file_6

cat("输出目录:", base_dir, "\n")
cat("完成标记文件:", complete_file, "\n")

# 确保输出目录存在
if (!dir.exists(base_dir)) {
    dir.create(base_dir, recursive = TRUE)
    cat("创建输出目录:", base_dir, "\n")
}

# 创建完成标记文件
writeLines(paste("分析完成时间:", Sys.time()), complete_file)

# 验证文件已创建
if (file.exists(complete_file)) {
    cat("完成标记文件已创建:", complete_file, "\n")
} else {
    cat("警告: 完成标记文件创建失败\n")
}

cat("=== 分析完全结束 ===\n")