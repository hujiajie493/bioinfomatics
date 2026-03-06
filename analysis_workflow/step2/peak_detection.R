# ===================================================
# 基于用户数据特征优化的 Orbitrap 尿液代谢组学参数
# ===================================================
setwd("/app")
cat("开始峰检测分析...\n")

# 加载必要的包
library(xcms)
library(MSnbase)
library(yaml)

cat("包加载完成\n")

# ========== 从配置文件读取参数 ==========
cat("读取配置文件...\n")
config <- read_yaml("/app/config/config.yaml")

cat("配置文件结构:\n")
print(names(config))

# 从配置文件构建路径
mzml_dir <- file.path(config$PATHS_CORES$OUTPUT_ROOT, "step1", "raw-data-mzml")
input_files <- list.files(mzml_dir, pattern = "\\.mzML$", full.names = TRUE)

output_path <- paste0(config$PATHS_CORES$OUTPUT_ROOT, "/step2/peak-detection")

cat("找到", length(input_files), "个 mzML 文件\n")
cat("输出路径:", output_path, "\n")

# 从配置文件获取峰检测参数
peak_params <- config$PEAK_DETECTION
param_ppm <- peak_params$ppm
param_peakwidth <- peak_params$peakwidth
param_snthresh <- peak_params$snthresh
param_prefilter <- peak_params$prefilter
param_noise <- peak_params$noise
param_mzdiff <- peak_params$mzdiff
param_fitgauss <- peak_params$fitgauss
param_mzCenterFun <- peak_params$mzCenterFun
param_integrate <- peak_params$integrate
param_verboseColumns <- peak_params$verboseColumns

# 分组参数
grouping_params <- config$PEAK_GROUPING
param_bw <- grouping_params$bw
param_minFraction <- grouping_params$minFraction
param_minSamples <- grouping_params$minSamples
param_binSize <- grouping_params$binSize
param_maxFeatures <- grouping_params$maxFeatures
param_groups_config <- config$GROUPS

cat("参数读取完成\n")
cat("param_ppm:", param_ppm, "\n")
cat("param_bw:", param_bw, "\n")

# 确保输出目录存在
if (!dir.exists(output_path)) {
    dir.create(output_path, recursive = TRUE)
    cat("创建输出目录:", output_path, "\n")
}

# 直接使用文件列表
mzml_files <- input_files

# 检查文件是否存在
cat("检查输入文件...\n")
existing_files <- character()
missing_files <- character()

for (file in mzml_files) {
    if (file.exists(file)) {
        existing_files <- c(existing_files, file)
    } else {
        missing_files <- c(missing_files, file)
    }
}

# 错误处理
if (length(existing_files) == 0) {
    stop("错误：没有找到任何有效的mzML文件！\n",
         "期望的文件：\n", paste(mzml_files, collapse="\n"), "\n",
         "当前工作目录：", getwd())
}

if (length(missing_files) > 0) {
    warning("以下文件不存在，将被跳过：\n", paste(missing_files, collapse="\n"))
}

cat("找到", length(existing_files), "个有效的mzML文件：\n")
for (file in existing_files[1:min(5, length(existing_files))]) {
    cat("  -", file, "\n")
}
if (length(existing_files) > 5) {
    cat("  ... 还有", length(existing_files) - 5, "个文件\n")
}

# 使用存在的文件继续处理
mzml_files <- existing_files

# ==================== 基于您数据特征的多层次参数设置 ====================

cat("设置峰检测参数...\n")
# 策略：使用多层次检测来同时捕获低强度和高强度信号
centwave_params <- CentWaveParam(
    ppm = param_ppm,               # 质量精度（ppm）
    peakwidth = param_peakwidth,   # 峰宽度
    snthresh = param_snthresh,     # 信噪比阈值
    prefilter = param_prefilter,   # 预过滤
    noise = param_noise,           # 噪声过滤
    mzdiff = param_mzdiff,         # 质量偏差
    fitgauss = param_fitgauss,     # 拟合高斯
    mzCenterFun = param_mzCenterFun, # 质量中心函数
    integrate = param_integrate,   # 积分
    verboseColumns = param_verboseColumns # 详细列
)

# 动态创建样本分组标签（基于文件名匹配）
create_sample_groups <- function(mzml_files, groups_config) {
  sample_groups <- sapply(basename(mzml_files), function(file) {
    # 提取文件名中的关键标识符
    file_id <- gsub("\\.mzML$", "", file, ignore.case = TRUE)
    
    # 存储匹配的分组
    matched_groups <- c()
    
    # 遍历所有分组配置（除了回退分组）
    for(group_name in names(groups_config)) {
      group <- groups_config[[group_name]]
      
      # 跳过回退分组（最后处理）
      if(!is.null(group$fallback) && group$fallback) next
      
      # 检查optional字段：如果为false则跳过该分组
      if(!is.null(group$optional) && !group$optional) next
      
      # 检查pattern是否匹配
      if(grepl(group$pattern, file_id)) {
        matched_groups <- c(matched_groups, group_name)
      }
    }
    
    # 处理匹配结果
    if(length(matched_groups) == 1) {
      return(matched_groups[1])
    } else if(length(matched_groups) > 1) {
      # 多个匹配，返回第一个（可以根据需要调整优先级）
      warning(paste("文件", file_id, "匹配多个分组:", paste(matched_groups, collapse=", ")))
      return(matched_groups[1])
    } else {
      # 没有匹配，使用回退分组
      for(group_name in names(groups_config)) {
        group <- groups_config[[group_name]]
        if(!is.null(group$fallback) && group$fallback) {
          return(group_name)
        }
      }
      return("Unknown")
    }
  })
  
  return(sample_groups)
}

cat("创建样本分组...\n")
sample_groups <- create_sample_groups(mzml_files, param_groups_config)

# 打印分组统计以验证
cat("\n=== 样本分组统计 ===\n")
print(table(sample_groups))

# 分组参数 - 针对宽动态范围优化
grouping_params_time <- PeakDensityParam(
    sampleGroups = sample_groups,  # 使用动态生成的标签
    
    # 更严格的参数，因为每组样本数较少
    bw = param_bw,                   # 保持较小的带宽以防止过度合并
    minFraction = param_minFraction,                 # 时间点分析需要更高一致性
    minSamples = param_minSamples,                    # 允许时间点特有特征
    binSize = param_binSize,
    maxFeatures = param_maxFeatures
)

# ==================== 执行分析 ====================
cat("开始读取数据...\n")
raw_data <- readMSData(mzml_files, mode = "onDisk", msLevel. = 1)

cat("执行峰检测（优化参数）...\n")
result <- findChromPeaks(raw_data, param = centwave_params)

cat("执行峰分组...\n")
result <- groupChromPeaks(result, param = grouping_params_time)

# ==================== 强度分层分析和质量控制 ====================

# 获取所有检测到的峰
all_peaks <- chromPeaks(result)

# 按强度分层分析
intensity_categories <- list(
    "超高强度" = all_peaks[all_peaks[, "maxo"] > 1e8, ],
    "中高强度" = all_peaks[all_peaks[, "maxo"] > 1e6 & all_peaks[, "maxo"] <= 1e8, ],
    "中低强度" = all_peaks[all_peaks[, "maxo"] > 1e4 & all_peaks[, "maxo"] <= 1e6, ],
    "低强度" = all_peaks[all_peaks[, "maxo"] <= 1e4, ]
)

# 输出分层统计
cat("\n=== 强度分层统计 ===\n")
for (category in names(intensity_categories)) {
    cat(sprintf("%s: %d 个峰 (%.1f%%)\n", 
                category, 
                nrow(intensity_categories[[category]]),
                nrow(intensity_categories[[category]])/nrow(all_peaks)*100))
}

# ==================== 保存优化后的结果 ====================

cat("保存结果...\n")

# 1. 保存完整峰表
write.csv(all_peaks, file.path(output_path, "optimized_peaks.csv"), row.names = FALSE)

# 2. 按强度分层保存
for (category in names(intensity_categories)) {
    if (nrow(intensity_categories[[category]]) > 0) {
        write.csv(intensity_categories[[category]], 
                  file.path(output_path, paste0("peaks_", category, ".csv")), 
                  row.names = FALSE)
    }
}

# 3. 保存特征定义
features <- featureDefinitions(result)
if (nrow(features) > 0) {
  # 转换列表列为字符
  for (col_name in colnames(features)) {
    if (is.list(features[[col_name]])) {
      features[[col_name]] <- sapply(features[[col_name]], function(x) {
        if (length(x) > 1) paste(x, collapse = ",") else as.character(x)
      })
    }
  }
  write.csv(features, file.path(output_path, "optimized_features.csv"), row.names = FALSE)
  cat("特征定义已保存\n")
} else {
  cat("警告：未检测到特征定义\n")
}

# 4. 生成强度分布图
png(file.path(output_path, "intensity_distribution.png"), width = 1000, height = 600)
hist(log10(all_peaks[, "maxo"]), breaks = 50, 
     main = "检测峰强度分布（对数尺度）",
     xlab = "log10(强度)", ylab = "峰数量",
     col = "lightblue", border = "black")
abline(v = log10(c(1e4, 1e6, 1e8)), col = "red", lty = 2)
legend("topright", legend = c("1e4", "1e6", "1e8"), col = "red", lty = 2)
dev.off()

cat("\n分析完成！优化参数已应用。\n")
cat("检测到的峰总数:", nrow(all_peaks), "\n")
cat("特征总数:", nrow(features), "\n")

# ==================== 创建完成标记 ====================
cat("创建完成标记文件...\n")

# 创建完成标记文件
complete_file <- file.path(output_path, "complete.txt")
writeLines(paste("分析完成时间:", Sys.time()), complete_file)

# 验证文件已创建
if (file.exists(complete_file)) {
    cat("完成标记文件已创建:", complete_file, "\n")
} else {
    cat("警告: 完成标记文件创建失败\n")
}

cat("=== 分析完全结束 ===\n")
