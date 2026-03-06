##############################################################################
### 第一部分：定义 LamaParama 类和相关函数（修复版）
##############################################################################

#' @title Landmark-based alignment: aligning a dataset against an external reference
#' @aliases LamaParama-class
#' @description
#' Alignment is achieved using the [adjustRtime()] method with a `param` of
#' class `LamaParama`. This method corrects retention time by aligning
#' chromatographic data with an external reference dataset.
#' @export
setClass("LamaParama",
         slots = c(
           lamas = "matrix",
           method = "character",
           span = "numeric",
           ppm = "numeric",
           tolerance = "numeric",
           toleranceRt = "numeric",
           outlierTolerance = "numeric",
           zeroWeight = "numeric",
           bs = "character",
           nChromPeaks = "numeric",
           rtMap = "list"
         ),
         prototype = list(
           method = "loess",
           span = 0.3,
           ppm = 15,
           tolerance = 0,
           toleranceRt = 15,
           outlierTolerance = 3,
           zeroWeight = 10,
           bs = "tp",
           nChromPeaks = numeric(),
           rtMap = list()
         )
)

#' @export
#' @rdname LamaParama
LamaParama <- function(lamas, method = c("loess", "gam"), span = 0.3, ppm = 15,
                       tolerance = 0, toleranceRt = 15, outlierTolerance = 3,
                       zeroWeight = 10, bs = "tp") {
  method <- match.arg(method)
  new("LamaParama", 
      lamas = as.matrix(lamas),
      method = method,
      span = span,
      ppm = ppm,
      tolerance = tolerance,
      toleranceRt = toleranceRt,
      outlierTolerance = outlierTolerance,
      zeroWeight = zeroWeight,
      bs = bs)
}

# 修复：使用显式命名空间调用 mclosest
.match_reference_anchors <- function(obs_peaks, ref_anchors, ppm = 20,
                                    tolerance = 0, toleranceRt = 5) {
  # 检查 MetaboCoreUtils 包是否可用
  if (!requireNamespace("MetaboCoreUtils", quietly = TRUE)) {
    stop("MetaboCoreUtils package is required but not available")
  }
  
  # 使用显式命名空间调用
  idx <- MetaboCoreUtils::mclosest(obs_peaks, ref_anchors,
                                  ppm = c(ppm, 0), 
                                  tolerance = c(tolerance, toleranceRt))
  nna <- !is.na(idx)
  idx <- cbind(obs = which(nna), ref = idx[nna])
  dups <- idx[duplicated(idx[, 2L]), 2L]
  idx <- idx[!idx[, 2L] %in% dups, , drop = FALSE]
  data.frame(ref = ref_anchors[idx[, 2L], 2L],
             obs = obs_peaks[idx[, 1L], 2L],
             chromPeaksId = rownames(obs_peaks[idx[, 1L], , drop = FALSE]))
}

#' @importFrom stats predict loess approx resid
.adjust_rt_model <- function(rt_raw,
                             method = c("loess", "gam"),
                             rt_map,
                             span = 0.5,
                             resid_ratio = 3,
                             zero_weight = 10,
                             bs = "tp") {
  model <- .rt_model(method = method,
                     rt_map, span = span,
                     resid_ratio = resid_ratio,
                     zero_weight = zero_weight,
                     bs = bs)
  adj <- predict(model, newdata = data.frame(obs = rt_raw))
  if (is.unsorted(adj, na.rm = TRUE)) {
    warning("Adjusted retention times are not sorted, applying linear interpolation")
    adj <- approx(rt_raw, adj, xout = rt_raw, rule = 2)$y
  }
  adj
}

.rt_model <- function(method = c("loess", "gam"),
                      rt_map, span = 0.5,
                      resid_ratio = 3,
                      zero_weight = 10,
                      bs = "tp") {
  rt_map <- rt_map[order(rt_map$obs), c("ref", "obs")]
  rt_map <- rbind(c(0, 0), rt_map)
  weights <- rep(1, nrow(rt_map))
  weights[1L] <- zero_weight
  
  if (method == "gam") {
    if (!requireNamespace("mgcv", quietly = TRUE))
      stop("'method = \"gam\"' requires the package 'mgcv'. Please install it.")
    model <- mgcv::gam(ref ~ s(obs, bs = bs), weights = weights, data = rt_map)
  } else {
    model <- loess(ref ~ obs, data = rt_map, span = span, weights = weights)
  }
  
  SSq <- resid(model)^2
  meanSSq <- mean(SSq)
  not_outlier <- (SSq / meanSSq) < resid_ratio
  
  if (any(!not_outlier)) {
    not_outlier[1] <- TRUE
    rt_map <- rt_map[not_outlier, , drop = FALSE]
    weights <- weights[not_outlier]
    if (method == "gam") {
      model <- mgcv::gam(ref ~ s(obs, bs = "tp"), weights = weights, data = rt_map)
    } else {
      model <- loess(ref ~ obs, data = rt_map, span = span, weights = weights)
    }
  }
  model
}

#' @export
#' @rdname LamaParama
matchLamasChromPeaks <- function(object, param, BPPARAM = BiocParallel::bpparam()) {
  if (!inherits(object, "XCMSnExp")) 
    stop("'object' must be an XCMSnExp object")
  
  # 修复：确保 MetaboCoreUtils 在并行环境中可用
  if (!requireNamespace("MetaboCoreUtils", quietly = TRUE)) {
    stop("MetaboCoreUtils package is required but not available")
  }
  
  f <- factor(xcms::chromPeaks(object)[, "sample"], 
              levels = seq_along(MSnbase::fileNames(object)))
  cp_raw <- split.data.frame(xcms::chromPeaks(object)[, c("mz", "rt")], f)
  param@nChromPeaks <- vapply(cp_raw, nrow, numeric(1))
  
  # 修复：在并行计算中确保包可用
  param@rtMap <- BiocParallel::bplapply(cp_raw, FUN = function(x) {
    # 在每个工作进程中加载包
    if (!requireNamespace("MetaboCoreUtils", quietly = TRUE)) {
      stop("MetaboCoreUtils not available in worker process")
    }
    .match_reference_anchors(obs_peaks = x, ref_anchors = param@lamas,
                             ppm = param@ppm, tolerance = param@tolerance,
                             toleranceRt = param@toleranceRt)
  }, BPPARAM = BPPARAM)
  param
}

#' @export
#' @rdname LamaParama
summarizeLamaMatch <- function(param) {
  if (!inherits(param, "LamaParama"))
    stop("The input needs to be of class 'LamaParama'")
  if (length(param@nChromPeaks) == 0 || length(param@rtMap) == 0)
    stop("Please run `matchLamasChromPeaks` first.")
  
  res <- data.frame(Total_peaks = param@nChromPeaks,
                    Matched_peaks = vapply(param@rtMap, nrow, numeric(1)),
                    Total_lamas = nrow(param@lamas))
  
  res_model <- lapply(param@rtMap, function(x) {
    if (nrow(x) > 0) {
      s <- summary(.rt_model(method = param@method,
                             rt_map = x, 
                             span = param@span,
                             resid_ratio = param@outlierTolerance,
                             zero_weight = param@zeroWeight,
                             bs = param@bs))
      s
    } else {
      NULL
    }
  })
  
  res$Model_summary <- res_model
  res
}

#' @export
#' @rdname LamaParama
matchedRtimes <- function(param) {
  if (!inherits(param, "LamaParama"))
    stop("The input needs to be of class 'LamaParama'")
  param@rtMap
}

##############################################################################
### 第二部分：主分析脚本（修复版）
##############################################################################

# 包管理和依赖检查
check_and_load_packages <- function() {
  required_packages <- c("xcms", "readr", "ggplot2", "dplyr", "tidyr", 
                        "mzR", "MSnbase", "BiocParallel", "MetaboCoreUtils")
  
  # 检查并安装缺失的包
  for (pkg in required_packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      message("安装缺失包: ", pkg)
      if (pkg %in% c("xcms", "mzR", "MSnbase", "BiocParallel", "MetaboCoreUtils")) {
        if (!requireNamespace("BiocManager", quietly = TRUE))
          install.packages("BiocManager")
        BiocManager::install(pkg)
      } else {
        install.packages(pkg)
      }
    }
  }
  
  # 加载所有包
  suppressPackageStartupMessages({
    library(xcms)
    library(readr)
    library(ggplot2)
    library(dplyr)
    library(tidyr)
    library(mzR)
    library(MSnbase)
    library(BiocParallel)
    library(MetaboCoreUtils)  # 关键：确保这个包被加载
  })
  
  message("所有必需包已成功加载")
}

# 执行包检查
check_and_load_packages()

# 1. 读取数据
input_dir <- snakemake@input$rt_file
features <- file.path(input_dir, "optimized_features.csv")
peaks_data <- file.path(input_dir, "optimized_peaks.csv")

# 手动构建 mzML 文件路径（修复关键问题）
mzml_dir <- "/users/jiajhu/my_project/results/step1/raw-data-mzml"
mzml_files <- list.files(mzml_dir, pattern = "\\.mzML$", full.names = TRUE)

# 调试信息
message("=== 调试信息 ===")
message("mzML 目录: ", mzml_dir)
message("找到的 mzML 文件数量: ", length(mzml_files))
message("前几个文件:")
if (length(mzml_files) > 0) {
  print(head(mzml_files))
} else {
  stop("错误：没有找到任何 mzML 文件！")
}

# 2. 创建输出目录函数
create_output_dirs <- function() {
  base_dir <- snakemake@input$rt_result_dir
  dirs <- c(
    file.path(base_dir, "rt_correction"),
    file.path(base_dir, "visulization"),
    file.path(base_dir, "rt_correction", "tables")
  )
  
  for (dir in dirs) {
    if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  }
  return(dirs)
}

# 3. 创建XCMSnExp对象（使用真实mzML文件）
create_xcms_object_from_mzml <- function(mzml_files) {
  if (length(mzml_files) == 0) {
    stop("未提供mzML文件")
  }
  
  # 检查文件是否存在
  message("检查 mzML 文件存在性...")
  file_exists <- file.exists(mzml_files)
  if (!all(file_exists)) {
    missing_files <- mzml_files[!file_exists]
    warning("以下mzML文件不存在: ", paste(missing_files, collapse = ", "))
    mzml_files <- mzml_files[file_exists]  # 只使用存在的文件
  }
  
  if (length(mzml_files) == 0) {
    stop("没有可用的mzML文件")
  }
  
  message("使用以下mzML文件: ", paste(basename(mzml_files), collapse = ", "))
  
  # 读取原始质谱数据
  message("正在读取mzML文件...")
  raw_data <- MSnbase::readMSData(mzml_files, mode = "onDisk")
  
  # 创建XCMSnExp对象
  xcms_obj <- as(raw_data, "XCMSnExp")
  
  # 读取 peaks_data（修复：需要先读取CSV文件）
  message("读取色谱峰数据...")
  if (is.character(peaks_data) && file.exists(peaks_data)) {
    peaks_df <- readr::read_csv(peaks_data)
  } else {
    stop("无法读取色谱峰数据文件: ", peaks_data)
  }
  
  # 准备色谱峰矩阵
  required_cols <- c("mz", "mzmin", "mzmax", "rt", "rtmin", "rtmax", 
                     "into", "intb", "maxo", "sn", "sample")
  
  # 检查列是否存在
  if (!all(required_cols %in% colnames(peaks_df))) {
    missing_cols <- setdiff(required_cols, colnames(peaks_df))
    stop("缺少必要的列: ", paste(missing_cols, collapse = ", "))
  }
  
  # 转换为矩阵格式
  peaks_matrix <- as.matrix(peaks_df[, required_cols])
  rownames(peaks_matrix) <- paste0("CP", seq_len(nrow(peaks_matrix)))
  
  # 将色谱峰数据添加到对象中
  chromPeaks(xcms_obj) <- peaks_matrix
  
  message("成功创建XCMSnExp对象")
  message("色谱峰数量: ", nrow(peaks_matrix))
  message("样本数量: ", length(unique(peaks_df$sample)))
  
  return(xcms_obj)
}

# 4. 选择高质量地标特征
get_landmarks <- function(features, min_qc_frequency = 8) {
  # 读取特征数据
  if (is.character(features) && file.exists(features)) {
    features_df <- readr::read_csv(features)
  } else {
    stop("无法读取特征数据文件: ", features)
  }
  
  qc_columns <- grep("^QC_", names(features_df), value = TRUE)
  
  if (length(qc_columns) == 0) {
    message("未找到QC列，使用所有特征作为地标")
    landmarks <- features_df[!is.na(features_df$mzmed) & !is.na(features_df$rtmed), ]
  } else {
    qc_counts <- rowSums(features_df[, qc_columns] >= min_qc_frequency, na.rm = TRUE)
    landmarks <- features_df[qc_counts >= 2 & !is.na(features_df$mzmed) & !is.na(features_df$rtmed), ]
  }
  
  message("从 ", nrow(features_df), " 个特征中选择了 ", nrow(landmarks), " 个作为地标")
  return(landmarks[, c("mzmed", "rtmed")])
}

# 5. 可视化函数
create_visualizations <- function(results, peaks_data, landmarks, 
                                  output_dir = snakemake@output$rt_result_dir) {
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  
  # 读取 peaks_data
  if (is.character(peaks_data) && file.exists(peaks_data)) {
    peaks_df <- readr::read_csv(peaks_data)
  } else {
    warning("无法读取色谱峰数据，跳过部分可视化")
    peaks_df <- NULL
  }
  
  # 地标分布图
  p1 <- ggplot(landmarks, aes(x = rtmed, y = mzmed)) +
    geom_point(alpha = 0.6, color = "steelblue") +
    labs(title = "Landmark Distribution", x = "Retention Time (sec)", y = "m/z") +
    theme_minimal()
  
  ggsave(file.path(output_dir, "landmark_distribution.png"), p1, width = 8, height = 6)
  
  # 保留时间分布图（如果有色谱峰数据）
  if (!is.null(peaks_df)) {
    p2 <- ggplot(peaks_df, aes(x = rt)) +
      geom_histogram(fill = "purple", alpha = 0.7, bins = 100) +
      labs(title = "Retention Time Distribution", x = "Retention Time (sec)", y = "Count") +
      theme_minimal()
    
    ggsave(file.path(output_dir, "rt_distribution.png"), p2, width = 8, height = 6)
  }
  
  # 匹配情况图
  if (!is.null(results$summary)) {
    match_data <- data.frame(
      sample = seq_along(results$summary$Matched_peaks),
      matched = results$summary$Matched_peaks,
      total = results$summary$Total_peaks
    )
    
    p3 <- ggplot(match_data, aes(x = factor(sample), y = matched/total)) +
      geom_col(fill = "forestgreen", alpha = 0.8) +
      labs(title = "Matching Rate by Sample", 
           x = "Sample", 
           y = "Matching Rate") +
      ylim(0, 1) +
      theme_minimal()
    
    ggsave(file.path(output_dir, "matching_rate.png"), p3, width = 10, height = 6)
  }
  
  message("Visualizations saved to: ", output_dir)
}

# 6. 执行保留时间校正
perform_rt_correction <- function(xcms_obj, landmarks) {
  if (nrow(landmarks) < 5) {
    warning("Too few landmarks (", nrow(landmarks), "), skipping correction")
    return(list(
      corrected_data = xcms_obj,
      summary = data.frame(
        Total_peaks = nrow(chromPeaks(xcms_obj)),
        Matched_peaks = 0,
        Total_lamas = nrow(landmarks)
      )
    ))
  }
  
  # 创建参数对象
  param <- LamaParama(
    lamas = as.matrix(landmarks),
    method = "loess",
    span = 0.3,
    ppm = 15,
    tolerance = 0,
    toleranceRt = 15
  )
  
  # 匹配地标和色谱峰
  message("Matching landmarks to chromatographic peaks...")
  param_matched <- matchLamasChromPeaks(xcms_obj, param)
  
  # 应用校正
  message("Applying retention time correction...")
  
  # 获取原始保留时间
  rtime_raw <- xcms::rtime(xcms_obj, bySample = TRUE)
  
  # 对每个样本应用校正
  rtime_adj <- lapply(seq_along(rtime_raw), function(i) {
    if (i <= length(param_matched@rtMap) && nrow(param_matched@rtMap[[i]]) > 0) {
      adjusted_rt <- .adjust_rt_model(
        rt_raw = rtime_raw[[i]],
        method = param_matched@method,
        rt_map = param_matched@rtMap[[i]],
        span = param_matched@span,
        resid_ratio = param_matched@outlierTolerance,
        zero_weight = param_matched@zeroWeight,
        bs = param_matched@bs
      )
      
      # 检查调整后的保留时间是否有NA值
      if (any(is.na(adjusted_rt))) {
        warning("Sample ", i, " has NA values in adjusted retention times. Using original RT.")
        return(rtime_raw[[i]])
      }
      
      # 检查调整后的保留时间是否有效
      if (length(adjusted_rt) != length(rtime_raw[[i]])) {
        warning("Sample ", i, " adjusted RT length mismatch. Using original RT.")
        return(rtime_raw[[i]])
      }
      
      return(adjusted_rt)
    } else {
      warning("No matches for sample ", i, ", using original retention times")
      return(rtime_raw[[i]])
    }
  })
  
  # 修复：添加整体验证
  # 检查所有样本的调整后保留时间
  valid_adj <- sapply(rtime_adj, function(rt) {
    !any(is.na(rt)) && length(rt) > 0 && all(is.finite(rt))
  })
  
  if (sum(valid_adj) < length(rtime_adj) * 0.5) {
    warning("More than 50% samples have invalid adjusted RT. Correction may not be reliable.")
  }
  
  # 创建校正后的对象
  corrected <- xcms_obj
  
  # 修复：安全地设置调整后的保留时间
  tryCatch({
    xcms::adjustedRtime(corrected) <- rtime_adj
    message("Successfully applied retention time correction")
  }, error = function(e) {
    warning("Failed to set adjusted retention times: ", e$message)
    warning("Using original retention times instead")
    # 保持原始保留时间
    return(list(
      corrected_data = xcms_obj,
      summary = summarizeLamaMatch(param_matched)
    ))
  })
  
  return(list(
    corrected_data = corrected,
    summary = summarizeLamaMatch(param_matched)
  ))
}

# 7. 保存结果函数
save_results <- function(results, landmarks, output_dir = snakemake@output$rt_result_dir){
  # 保存校正后的对象
  saveRDS(results$corrected_data, file.path(output_dir, "rt_corrected.rds"))
  
  # 保存地标特征
  write_csv(landmarks, file.path(output_dir, "selected_landmarks.csv"))
  
  # 保存校正摘要
  if (!is.null(results$summary)) {
    write_csv(results$summary, file.path(output_dir, "correction_summary.csv"))
  }
  
  message("Results saved to: ", output_dir)
}

# 8. 主工作流函数
main_workflow <- function() {
  # 创建输出目录
  create_output_dirs()
  
  # 创建XCMS对象（使用真实mzML文件）
  message("Creating XCMSnExp object from mzML files...")
  xcms_result <- create_xcms_object_from_mzml(mzml_files)  # 使用手动构建的路径
  
  # 选择地标
  message("Selecting landmark features...")
  landmarks <- get_landmarks(features)
  
  # 执行校正
  message("Performing retention time correction...")
  results <- perform_rt_correction(xcms_result, landmarks)
  
  # 创建可视化
  message("Creating visualizations...")
  create_visualizations(results, peaks_data, landmarks)
  
  # 保存结果
  message("Saving results...")
  save_results(results, landmarks)
  
  # 生成报告
  message("Retention time correction completed!")
  if (!is.null(results$summary)) {
    match_rate <- mean(results$summary$Matched_peaks / results$summary$Total_peaks, na.rm = TRUE)
    message("Average matching rate: ", round(match_rate * 100, 2), "%")
  }
  
  return(results)
}

# 执行主工作流
final_results <- main_workflow()
# 执行主工作流
final_results <- main_workflow()

# ==================== 创建完成标记 ====================
cat("创建完成标记文件...\n")

# 使用 Snakemake 的输出路径
base_dir <- snakemake@output$rt_result_dir
complete_file <- snakemake@output$complete_file_3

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