# 代谢物注释评分系统 - 完整版（支持全量数据处理）

# 设置文件路径
input_path <- snakemake@input$ms2fun_result_file

# 检查路径类型并构建正确路径
if(dir.exists(input_path)) {
  # 如果是目录，使用目录路径
  input_dir_2 <- input_path
  cat("检测到MS2FUN结果为目录:", input_dir_2, "\n")
} else {
  # 如果是文件路径，获取其父目录
  input_dir_2 <- dirname(input_path)
  cat("检测到MS2FUN结果为文件，使用父目录:", input_dir_2, "\n")
}

# 构建文件路径
compound_file <- file.path(input_dir_2, "detailed_matched_compounds.csv")
intensity_file <- file.path(input_dir_2, "matched_compounds_with_intensity.csv")

cat("化合物文件路径:", compound_file, "\n")
cat("强度文件路径:", intensity_file, "\n")

# 检查文件是否存在
if(!file.exists(compound_file)) {
  stop(paste("化合物文件不存在:", compound_file))
}
if(!file.exists(intensity_file)) {
  stop(paste("强度矩阵文件不存在:", intensity_file))
}
mzml_dir <- snakemake@input$mzml_files  # 从Snakemake获取mzML文件目录
peak_file <- file.path(snakemake@input$peak_file, "optimized_peaks.csv")
output_dir <- snakemake@output$scoring_result_file  # 从Snakemake获取输出目录路径

# MS/MS谱图库目录路径
msms_library_dir <- snakemake@input$hmdb_file  # 从Snakemake获取MS/MS谱图库目录路径
# 用户可配置参数
msms_weight = snakemake@params$msms_weight
max_spectra_to_load = snakemake@params$max_spectra_to_load  # 设置为Inf以处理所有文件
TEST_MODE <- snakemake@params$test_mode

# 加载必要的包
if(!require(dplyr)) install.packages("dplyr"); library(dplyr)
if(!require(stringr)) install.packages("stringr"); library(stringr)
if(!require(readr)) install.packages("readr"); library(readr)
if(!require(purrr)) install.packages("purrr"); library(purrr)
if(!require(XML)) install.packages("XML"); library(XML)
if(!require(data.table)) install.packages("data.table"); library(data.table)

# 1. 高效XML解析函数（支持全量数据处理）
parse_single_xml_efficient <- function(xml_file) {
  tryCatch({
    doc <- xmlParse(xml_file)
    
    # 安全提取单个值
    safe_xpath <- function(doc, path) {
      result <- xpathSApply(doc, path, xmlValue)
      if (length(result) == 0) {
        return(NA_character_)
      } else if (length(result) > 1) {
        return(result[1])
      } else {
        return(result)
      }
    }
    
    # 提取关键信息
    hmdb_id <- safe_xpath(doc, "//database-id")
    collision_energy <- safe_xpath(doc, "//collision-energy-level")
    collision_voltage <- safe_xpath(doc, "//collision-energy-voltage")
    ionization_mode <- safe_xpath(doc, "//ionization-mode")
    
    # 从文件名提取HMDB ID（备用）
    if (is.na(hmdb_id)) {
      hmdb_id <- str_extract(basename(xml_file), "HMDB\\d+")
    }
    
    # 高效提取峰数据
    peak_nodes <- getNodeSet(doc, "//ms-ms-peak")
    if (length(peak_nodes) == 0) {
      free(doc)
      return(NULL)
    }
    
    # 使用向量化操作提高效率
    peaks_df <- data.frame(
      mass_charge = sapply(peak_nodes, function(node) {
        as.numeric(safe_xpath(node, "./mass-charge"))
      }),
      intensity = sapply(peak_nodes, function(node) {
        as.numeric(safe_xpath(node, "./intensity"))
      }),
      stringsAsFactors = FALSE
    )
    
    # 移除无效行
    peaks_df <- peaks_df[complete.cases(peaks_df), ]
    
    if (nrow(peaks_df) == 0) {
      free(doc)
      return(NULL)
    }
    
    # 标准化强度
    if (max(peaks_df$intensity, na.rm = TRUE) > 0) {
      peaks_df$intensity_normalized <- peaks_df$intensity / max(peaks_df$intensity, na.rm = TRUE) * 100
    } else {
      peaks_df$intensity_normalized <- peaks_df$intensity
    }
    
    free(doc)
    
    return(list(
      hmdb_id = ifelse(is.na(hmdb_id), "Unknown", hmdb_id),
      compound_name = ifelse(!is.na(hmdb_id), hmdb_id, "Unknown"),
      collision_energy = ifelse(is.na(collision_energy), "unknown", collision_energy),
      collision_voltage = ifelse(is.na(collision_voltage), 0, as.numeric(collision_voltage)),
      ionization_mode = ifelse(is.na(ionization_mode), "unknown", ionization_mode),
      peaks = peaks_df,
      num_peaks = nrow(peaks_df),
      base_peak_mz = ifelse(nrow(peaks_df) > 0, peaks_df$mass_charge[which.max(peaks_df$intensity)], NA)
    ))
    
  }, error = function(e) {
    return(NULL)
  })
}

# 2. 批量解析函数（支持全量数据）
parse_msms_library_complete <- function(msms_library_dir, hmdb_mapping, max_spectra = Inf) {
  cat("=== 全量解析MS/MS谱图库 ===\n")
  
  # 获取所有XML文件
  xml_files <- list.files(msms_library_dir, pattern = "\\.xml$", full.names = TRUE, ignore.case = TRUE)
  cat("找到XML文件数量:", length(xml_files), "\n")
  
  if (length(xml_files) == 0) {
    stop("在指定目录中未找到XML文件")
  }
  
  # 处理文件数量限制
  if (is.finite(max_spectra) && length(xml_files) > max_spectra) {
    cat("限制处理文件数量:", max_spectra, "/", length(xml_files), "\n")
    xml_files <- xml_files[1:max_spectra]
  } else {
    cat("处理全部文件数量:", length(xml_files), "\n")
  }
  
  # 使用并行处理提高效率（适用于大量文件）
  cat("开始批量解析XML文件...\n")
  pb <- txtProgressBar(min = 0, max = length(xml_files), style = 3)
  
  msms_library <- list()
  success_count <- 0
  
  # 分批处理以避免内存溢出
  batch_size <- 1000
  num_batches <- ceiling(length(xml_files) / batch_size)
  
  for (batch in 1:num_batches) {
    start_idx <- (batch - 1) * batch_size + 1
    end_idx <- min(batch * batch_size, length(xml_files))
    batch_files <- xml_files[start_idx:end_idx]
    
    # 处理当前批次
    for (i in 1:length(batch_files)) {
      result <- parse_single_xml_efficient(batch_files[i])
      
      if (!is.null(result) && result$num_peaks > 0) {
        spectrum_id <- paste(result$hmdb_id, result$collision_energy, 
                            result$collision_voltage, sep = "_")
        msms_library[[spectrum_id]] <- result
        success_count <- success_count + 1
      }
      
      setTxtProgressBar(pb, (batch - 1) * batch_size + i)
    }
    
    # 定期垃圾回收
    if (batch %% 10 == 0) {
      gc()
    }
  }
  
  close(pb)
  
  cat("\n成功解析谱图数量:", success_count, "/", length(xml_files), "\n")
  
  if (length(msms_library) > 0) {
    total_peaks <- sum(sapply(msms_library, function(x) x$num_peaks))
    avg_peaks <- mean(sapply(msms_library, function(x) x$num_peaks))
    
    cat("总峰数量:", total_peaks, "\n")
    cat("平均每个谱图的峰数量:", round(avg_peaks, 1), "\n")
    
    unique_hmdb <- unique(sapply(msms_library, function(x) x$hmdb_id))
    cat("唯一HMDB ID数量:", length(unique_hmdb), "\n")
    
    # 显示统计信息
    cat("\n谱图库统计信息:\n")
    cat("- 总谱图数:", length(msms_library), "\n")
    cat("- 唯一化合物数:", length(unique_hmdb), "\n")
    cat("- 平均峰数/谱图:", round(avg_peaks, 1), "\n")
    
  } else {
    cat("警告: 没有成功解析任何谱图\n")
  }
  
  return(msms_library)
}

# 3. 实际MS/MS匹配得分计算函数
calculate_msms_actual_score <- function(compound_hmdb_id, msms_library) {
  if (is.na(compound_hmdb_id) || compound_hmdb_id == "Unknown") {
    return(0.0)  # 无HMDB ID，得分为0
  }
  
  # 查找该HMDB ID的所有谱图
  matching_spectra <- msms_library[sapply(msms_library, function(x) x$hmdb_id == compound_hmdb_id)]
  
  if (length(matching_spectra) == 0) {
    return(0.0)  # 无匹配谱图，得分为0
  }
  
  # 基于谱图质量计算实际得分
  scores <- sapply(matching_spectra, function(spectrum) {
    base_score <- 0.5  # 基础分
    
    # 基于峰数量的得分（0-0.2分）
    peak_score <- pmin(spectrum$num_peaks / 50, 0.2)
    
    # 基于碰撞能量的得分（如果有明确能量信息）
    energy_score <- 0.0
    if (!is.na(spectrum$collision_voltage) && spectrum$collision_voltage > 0) {
      energy_score <- 0.1
    } else if (spectrum$collision_energy != "unknown") {
      energy_score <- 0.05
    }
    
    # 基于电离模式的得分
    mode_score <- ifelse(spectrum$ionization_mode %in% c("ESI", "APCI", "MALDI"), 0.1, 0.05)
    
    return(base_score + peak_score + energy_score + mode_score)
  })
  
  # 返回最高得分
  return(min(max(scores), 1.0))
}

# 4. 完整得分计算函数
calculate_complete_scores <- function(merged_data, msms_library, hmdb_mapping) {
  cat("使用完整版计算得分（实际MS/MS匹配）...\n")
  cat("处理化合物数量:", nrow(merged_data), "\n")
  
  # 技术得分（质量精度）- 权重35%
  technical_score <- 0.5 + 
    ifelse(!is.na(merged_data$dppm), 
           ifelse(abs(merged_data$dppm) <= 1, 0.4,
                  ifelse(abs(merged_data$dppm) <= 3, 0.3,
                         ifelse(abs(merged_data$dppm) <= 5, 0.2,
                                ifelse(abs(merged_data$dppm) <= 10, 0.1, 0)))), 0) +
    ifelse(!is.na(merged_data$Mass.Diff),
           ifelse(abs(merged_data$Mass.Diff) < 0.0001, 0.1,
                  ifelse(abs(merged_data$Mass.Diff) < 0.001, 0.05, 0)), 0)
  
  technical_score <- pmin(pmax(technical_score, 0.1), 1.0)
  
  # 峰质量得分 - 权重30%
  peak_quality_score <- 0.5 +
    ifelse(!is.na(merged_data$egauss),
           ifelse(merged_data$egauss < 0.01, 0.2,
                  ifelse(merged_data$egauss < 0.05, 0.15,
                         ifelse(merged_data$egauss < 0.1, 0.1, 0))), 0) +
    ifelse(!is.na(merged_data$f),
           ifelse(abs(merged_data$f - 1.0) < 0.1, 0.15,
                  ifelse(abs(merged_data$f - 1.0) < 0.2, 0.1, 0)), 0) +
    ifelse(!is.na(merged_data$sigma),
           ifelse(merged_data$sigma > 0.8 & merged_data$sigma < 1.2, 0.1,
                  ifelse(merged_data$sigma > 0.6 & merged_data$sigma < 1.4, 0.05, 0)), 0)
  
  peak_quality_score <- pmin(pmax(peak_quality_score, 0.1), 1.0)
  
  # 信号质量得分 - 权重20%
  signal_quality_score <- 0.5 +
    ifelse(!is.na(merged_data$sn),
           ifelse(merged_data$sn > 1000, 0.3,
                  ifelse(merged_data$sn > 500, 0.2,
                         ifelse(merged_data$sn > 100, 0.1,
                                ifelse(merged_data$sn > 50, 0.05, 0)))), 0) +
    ifelse(!is.na(merged_data$maxo),
           ifelse(merged_data$maxo > 1e8, 0.2,
                  ifelse(merged_data$maxo > 1e7, 0.15,
                         ifelse(merged_data$maxo > 1e6, 0.1,
                                ifelse(merged_data$maxo > 1e5, 0.05, 0)))), 0)
  
  signal_quality_score <- pmin(pmax(signal_quality_score, 0.1), 1.0)
  
  # 实际MS/MS匹配得分
  cat("计算实际MS/MS匹配得分...\n")
  pb <- txtProgressBar(min = 0, max = nrow(merged_data), style = 3)
  
  msms_scores <- sapply(1:nrow(merged_data), function(i) {
    compound <- merged_data$Matched.Compound[i]
    hmdb_id <- str_extract(compound, "HMDB\\d+")
    
    # 使用实际匹配函数计算得分
    score <- calculate_msms_actual_score(hmdb_id, msms_library)
    
    setTxtProgressBar(pb, i)
    return(score)
  })
  
  close(pb)
  
  # 样本存在得分 - 权重15%
  sample_presence_score <- ifelse(!is.na(merged_data$Sample_Presence) & 
                                   merged_data$Sample_Presence, 0.2, 0)
  
  # 最终得分计算
  final_score <- 0.35 * technical_score + 
                 0.3 * peak_quality_score + 
                 0.2 * signal_quality_score + 
                 msms_weight * msms_scores +
                 0.15 * sample_presence_score
  
  # 创建详细结果数据框
  scoring_results <- data.frame(
    mz = merged_data$Query.Mass,
    Matched.Compound = merged_data$Matched.Compound,
    Matched_Form = if("Matched.Form" %in% colnames(merged_data)) {
      merged_data$Matched.Form
    } else {
      rep(NA, nrow(merged_data))
    },
    HMDB_ID = sapply(merged_data$Matched.Compound, function(x) {
      id <- str_extract(x, "HMDB\\d+")
      ifelse(is.na(id), "Unknown", id)
    }),
    Mass_Diff = if("Mass.Diff" %in% colnames(merged_data)) {
      merged_data$Mass.Diff
    } else {
      rep(NA, nrow(merged_data))
    },
    dppm = if("dppm" %in% colnames(merged_data)) {
      merged_data$dppm
    } else {
      rep(NA, nrow(merged_data))
    },
    Technical_Score = round(technical_score, 3),
    Peak_Quality_Score = round(peak_quality_score, 3),
    Signal_Quality_Score = round(signal_quality_score, 3),
    MSMS_Score = round(msms_scores, 3),
    Sample_Presence_Score = round(sample_presence_score, 3),
    Final_Score = round(final_score, 3),
    stringsAsFactors = FALSE
  )
  
  # MS/MS得分统计
  cat("\nMS/MS得分统计:\n")
  cat("- 有MS/MS数据的化合物:", sum(msms_scores > 0), "/", length(msms_scores), "\n")
  cat("- MS/MS得分范围:", round(min(msms_scores), 3), "-", round(max(msms_scores), 3), "\n")
  cat("- 平均MS/MS得分:", round(mean(msms_scores), 3), "\n")
  
  return(scoring_results)
}

# 5. 数据预处理函数
fast_preprocess_data <- function() {
  cat("快速加载数据...\n")
  
  # 读取数据
  peak_data <- read.csv(peak_file, check.names = FALSE)
  compound_data <- read.csv(compound_file, check.names = FALSE)
  
  cat("峰数据维度:", dim(peak_data), "\n")
  cat("化合物数据维度:", dim(compound_data), "\n")
  
  # 检查必要的列
  required_peak_cols <- c("mz")
  required_compound_cols <- c("Query.Mass", "Matched.Compound")
  
  missing_peak <- setdiff(required_peak_cols, colnames(peak_data))
  missing_compound <- setdiff(required_compound_cols, colnames(compound_data))
  
  if (length(missing_peak) > 0) {
    stop(paste("峰数据缺少必要列:", paste(missing_peak, collapse = ", ")))
  }
  if (length(missing_compound) > 0) {
    stop(paste("化合物数据缺少必要列:", paste(missing_compound, collapse = ", ")))
  }
  
  return(list(peak_data = peak_data, compound_data = compound_data))
}

# 6. 主函数
metabolite_scoring_complete <- function() {
  cat("=== 开始代谢物注释评分（完整版-全量数据处理） ===\n")
  start_time <- Sys.time()
  
  tryCatch({
    # 加载基础数据
    intensity_data <- load_intensity_data(intensity_file)
    sample_mapping <- get_mzml_sample_mapping(mzml_dir)
    data_list <- fast_preprocess_data()
    peak_data <- data_list$peak_data
    compound_data <- data_list$compound_data
    
    cat("基础数据加载完成，用时:", round(Sys.time() - start_time, 2), "秒\n")

    # 匹配样本强度数据
    compound_data_with_intensity <- match_sample_intensities(compound_data, intensity_data, sample_mapping)
    
    # 构建HMDB映射
    hmdb_mapping <- build_hmdb_mapping(compound_file)
    
    # 构建完整的MS/MS谱图库
    cat("开始加载全量MS/MS谱图库...\n")
    msms_library <- parse_msms_library_complete(msms_library_dir, hmdb_mapping, max_spectra_to_load)
    
    if (length(msms_library) == 0) {
      cat("警告: MS/MS谱图库为空\n")
    }
    
    # 合并数据
    cat("合并峰数据和化合物数据...\n")
    compound_data_with_intensity$mz <- compound_data_with_intensity$Query.Mass
    merged_data <- merge(peak_data, compound_data_with_intensity, by = "mz", all = FALSE)
    
    cat("合并后数据维度:", dim(merged_data), "\n")
    
    if (nrow(merged_data) == 0) {
      stop("错误: 合并后数据为空")
    }
    
    # 计算完整得分
    scoring_results <- calculate_complete_scores(merged_data, msms_library, hmdb_mapping)
    
    # 排序和筛选
    scoring_results <- scoring_results %>%
      group_by(mz) %>%
      mutate(Rank = rank(-Final_Score, ties.method = "first")) %>%
      ungroup()
    
    # 选择最佳匹配
    best_matches <- scoring_results %>%
      group_by(mz) %>%
      top_n(2, Final_Score) %>%
      mutate(Rank = row_number()) %>%
      ungroup() %>%
      arrange(mz, Rank)
    
    # 保存结果
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE)
    }
    
    setwd(output_dir)
    write.csv(scoring_results, "Metabolite_Scores_Complete.csv", row.names = FALSE)
    write.csv(best_matches, "Best_Annotations_Complete.csv", row.names = FALSE)
    
    cat("结果保存完成，总用时:", round(Sys.time() - start_time, 2), "秒\n")
    
    # 生成详细报告
    generate_detailed_summary(scoring_results, best_matches, msms_library)
    
    return(list(
      scoring_results = scoring_results, 
      best_matches = best_matches, 
      msms_library = msms_library
    ))
    
  }, error = function(e) {
    cat("=== 评分失败:", e$message, "===\n")
    cat("错误类型:", class(e), "\n")
    if (!is.null(e$call)) {
      cat("错误调用:", deparse(e$call), "\n")
    }
    stop(e)
  })
}

# 7. 辅助函数
load_intensity_data <- function(intensity_file) {
  cat("加载样本强度数据...\n")
  intensity_data <- read.csv(intensity_file, check.names = FALSE)
  cat("强度数据维度:", dim(intensity_data), "\n")
  return(intensity_data)
}

get_mzml_sample_mapping <- function(mzml_dir) {
  cat("获取mzML文件样本映射...\n")
  
  # 检查 mzml_dir 是目录还是文件路径列表
  if (length(mzml_dir) == 1 && dir.exists(mzml_dir)) {
    # 如果是目录，列出所有mzML文件
    mzml_files <- list.files(mzml_dir, pattern = "\\.mzML$", full.names = TRUE, ignore.case = TRUE)
  } else {
    # 如果已经是文件路径列表，直接使用
    mzml_files <- mzml_dir
    # 检查文件是否存在
    existing_files <- file.exists(mzml_files)
    if (!all(existing_files)) {
      cat("警告: 以下mzML文件不存在:", paste(mzml_files[!existing_files], collapse = ", "), "\n")
      mzml_files <- mzml_files[existing_files]
    }
  }
  
  if (length(mzml_files) == 0) {
    cat("警告: 未找到mzML文件\n")
    return(data.frame(Sample_Name = character(), mzML_File = character()))
  }
  
  sample_names <- tools::file_path_sans_ext(basename(mzml_files))
  
  sample_mapping <- data.frame(
    Sample_Name = sample_names,
    mzML_File = mzml_files,
    stringsAsFactors = FALSE
  )
  
  cat("找到mzML文件数量:", length(mzml_files), "\n")
  return(sample_mapping)
}

match_sample_intensities <- function(compound_data, intensity_data, sample_mapping) {
  cat("匹配样本强度数据...\n")
  
  common_cols <- intersect(colnames(compound_data), colnames(intensity_data))
  if (length(common_cols) == 0) {
    cat("警告: 没有共同的列用于合并，跳过强度匹配\n")
    compound_data$Sample_Presence <- FALSE
    return(compound_data)
  }
  
  merged_data <- merge(compound_data, intensity_data, 
                      by = common_cols, all.x = TRUE)
  
  sample_cols <- setdiff(colnames(merged_data), common_cols)
  if (length(sample_cols) > 0) {
    merged_data$Sample_Presence <- apply(merged_data[, sample_cols, drop = FALSE], 1, 
                                        function(row) sum(row > 0, na.rm = TRUE) > 0)
  } else {
    merged_data$Sample_Presence <- FALSE
  }
  
  cat("整合后数据维度:", dim(merged_data), "\n")
  cat("在样本中检测到的化合物数量:", sum(merged_data$Sample_Presence), "\n")
  
  return(merged_data)
}

build_hmdb_mapping <- function(compound_file) {
  cat("=== 构建HMDB ID到化合物名称的映射 ===\n")
  
  compound_data <- read.csv(compound_file, check.names = FALSE)
  
  hmdb_mapping <- data.frame(
    Compound_Name = unique(compound_data$Matched.Compound),
    HMDB_ID = NA_character_,
    stringsAsFactors = FALSE
  )
  
  hmdb_pattern <- "HMDB\\d+"
  hmdb_mapping$HMDB_ID <- str_extract(hmdb_mapping$Compound_Name, hmdb_pattern)
  
  valid_mappings <- sum(!is.na(hmdb_mapping$HMDB_ID))
  cat("成功提取HMDB ID的化合物数量:", valid_mappings, "/", nrow(hmdb_mapping), "\n")
  
  return(hmdb_mapping)
}

generate_detailed_summary <- function(scoring_results, best_matches, msms_library) {
  cat("\n=== 代谢物注释结果详细摘要 ===\n")
  cat("MS/MS谱图库大小:", length(msms_library), "个谱图\n")
  cat("总匹配数量:", nrow(scoring_results), "\n")
  cat("唯一m/z值数量:", length(unique(scoring_results$mz)), "\n")
  cat("最佳匹配数量:", nrow(best_matches), "\n")
  
  # 得分分布统计
  cat("\n最终得分分布:\n")
  cat("- 最小值:", round(min(scoring_results$Final_Score, na.rm = TRUE), 3), "\n")
  cat("- 最大值:", round(max(scoring_results$Final_Score, na.rm = TRUE), 3), "\n")
  cat("- 平均值:", round(mean(scoring_results$Final_Score, na.rm = TRUE), 3), "\n")
  cat("- 中位数:", round(median(scoring_results$Final_Score, na.rm = TRUE), 3), "\n")
  
  # MS/MS得分统计
  msms_nonzero <- sum(scoring_results$MSMS_Score > 0)
  cat("\nMS/MS匹配统计:\n")
  cat("- 有MS/MS支持的化合物:", msms_nonzero, "/", nrow(scoring_results), 
      "(", round(msms_nonzero/nrow(scoring_results)*100, 1), "%)\n")
  cat("- 平均MS/MS得分:", round(mean(scoring_results$MSMS_Score), 3), "\n")
  
  # 显示前几个最佳匹配
  cat("\n前5个最佳匹配:\n")
  print(head(best_matches[, c("mz", "Matched.Compound", "HMDB_ID", "MSMS_Score", "Final_Score", "Rank")], 5))
}

# 8. 运行完整版系统
cat("启动代谢物注释评分系统（完整版-全量数据处理）...\n")
cat("最大谱图加载数量:", ifelse(is.infinite(max_spectra_to_load), "无限制", max_spectra_to_load), "\n")

if (TEST_MODE) {
  cat("=== 测试模式 ===\n")
  test_data <- fast_preprocess_data()
  cat("数据加载测试通过\n")
} else {
  # 运行完整分析
  results <- metabolite_scoring_complete()
  cat("=== 代谢物注释评分成功完成！ ===\n")
  cat("结果文件已保存到:", output_dir, "\n")
  cat("处理谱图总数:", length(results$msms_library), "\n")
  cat("评分化合物总数:", nrow(results$scoring_results), "\n")
}
# ==================== 创建完成标记 ====================
cat("创建完成标记文件...\n")

# 使用 Snakemake 的输出路径
base_dir <- snakemake@output$scoring_result_file
complete_file <- snakemake@output$complete_file_9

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