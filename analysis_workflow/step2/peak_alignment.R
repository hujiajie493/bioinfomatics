#!/usr/bin/env Rscript
# 代谢组学数据处理 - 峰对齐步骤
# 作者：您的名字
# 日期：2025年10月18日

# 加载必要的包
library(xcms)
library(MSnbase)
library(BiocParallel)
library(progress)
library(openxlsx)

# 设置并行处理（根据您的系统调整核心数）
register(SnowParam(workers = 4))

# 1. 读取保留时间校正后的数据 ---------------------------------------------------
cat("步骤1: 读取保留时间校正后的数据...\n")
input_dir <- snakemake@input$alignment_file
alignment_file <- file.path(input_dir, "rt_corrected.rds")
corrected_data <- readRDS(alignment_file)

# 2. 准备实验设计信息 ---------------------------------------------------------
cat("步骤2: 准备实验设计信息...\n")

design_file <- snakemake@input$design_file
sample_info <- read.xlsx(design_file)

# 获取样本名称（从校正后的数据中）
data_sample_names <- sampleNames(corrected_data)

# 去除文件扩展名（如果存在）
clean_sample_names <- sub("\\.mzML$", "", data_sample_names)

# 创建分组向量（确保顺序与数据中的样本顺序一致）
sample_groups <- sapply(clean_sample_names, function(name) {
  match_row <- which(sample_info$SampleID == name)
  if (length(match_row) > 0) {
    return(sample_info$group[match_row[1]])
  } else {
    return(NA)
  }
})

# 检查并处理不匹配的样本
if (any(is.na(sample_groups))) {
  warning("以下样本在实验设计表中未找到匹配: ", 
          paste(names(which(is.na(sample_groups))), collapse = ", "))
  # 将NA替换为"Unknown"
  sample_groups[is.na(sample_groups)] <- "Unknown"
}

# 打印分组统计
print("样本分组统计:")
print(table(sample_groups))

# 3. 提取峰表数据 -------------------------------------------------------------
cat("步骤3: 提取峰表数据...\n")
peaks <- chromPeaks(corrected_data)

# 添加索引列（核心算法需要）
peaks <- cbind(peaks, index = seq_len(nrow(peaks)))

# 4. 设置峰对齐参数 -----------------------------------------------------------
cat("步骤4: 设置峰对齐参数...\n")
params <- list(
  peaks = peaks,
  sampleGroups = sample_groups,
  bw = snakemake@params$bw,
  minFraction = snakemake@params$minFraction,
  minSamples = snakemake@params$minSamples,
  binSize = snakemake@params$binSize,
  maxFeatures = snakemake@params$maxFeatures,
  sleep = snakemake@params$sleep
)

# 5. 执行峰对齐 --------------------------------------------------------------
cat("步骤5: 执行峰对齐...\n")
aligned_result <- do.call(do_groupChromPeaks_density, params)

# 6. 处理对齐结果 ------------------------------------------------------------
cat("步骤6: 处理对齐结果...\n")

# 提取特征定义
feature_definitions <- aligned_result

# 创建特征强度表
peak_index <- feature_definitions$peakidx
feature_table <- matrix(0, nrow = length(peak_index), ncol = length(sampleNames(corrected_data)))
colnames(feature_table) <- sampleNames(corrected_data)

for (i in seq_along(peak_index)) {
  idx <- peak_index[[i]]
  samples <- peaks[idx, "sample"]
  intensities <- peaks[idx, "into"]
  
  # 对于每个样本，取最大强度（如果有多个峰）
  for (s in unique(samples)) {
    sample_idx <- which(samples == s)
    max_intensity <- max(intensities[sample_idx])
    feature_table[i, s] <- max_intensity
  }
}

# 添加特征信息
feature_table <- cbind(
  mzmed = feature_definitions$mzmed,
  rtmed = feature_definitions$rtmed,
  npeaks = feature_definitions$npeaks,
  feature_table
)

# 7. 保存结果 ----------------------------------------------------------------
cat("步骤7: 保存结果...\n")

# 创建输出目录
output_dir <- snakemake@output$alignment_result_file
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 转换peakidx列为字符串格式
feature_definitions_csv <- feature_definitions
feature_definitions_csv$peakidx <- sapply(feature_definitions$peakidx, function(x) paste(x, collapse = ","))

# 保存特征定义
write.csv(feature_definitions_csv, file.path(output_dir, "feature_definitions.csv"), row.names = FALSE)

# 保存特征强度表
write.csv(feature_table, file.path(output_dir, "feature_intensity_table.csv"), row.names = FALSE)

# 保存完整R对象
saveRDS(list(
  feature_definitions = feature_definitions,
  feature_table = feature_table
), file.path(output_dir, "peak_alignment_results.rds"))

cat("峰对齐完成！结果已保存至:", output_dir, "\n")
# ==================== 创建完成标记 ====================
cat("创建完成标记文件...\n")

# 确保输出目录存在
if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    cat("创建输出目录:", output_dir, "\n")
}

# 创建完成标记文件
complete_file <- file.path(output_dir, "complete.txt")
writeLines(paste("分析完成时间:", Sys.time()), complete_file)

# 验证文件已创建
if (file.exists(complete_file)) {
    cat("完成标记文件已创建:", complete_file, "\n")
} else {
    cat("警告: 完成标记文件创建失败\n")
}

cat("=== 分析完全结束 ===\n")