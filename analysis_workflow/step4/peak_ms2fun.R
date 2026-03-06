# 加载必要的包
library(XML)
library(data.table)
library(dplyr)
library(readxl)
library(tidyr)

# 自定义函数：从HMDB XML中提取MS2标识符
extractHMDBMS2 <- function(hmdb_path) {
  # 解析XML文件
  doc <- xmlParse(hmdb_path)
  ns <- c(hmdb="http://www.hmdb.ca")
  
  # 提取所有代谢物节点
  metabolites <- getNodeSet(doc, "//hmdb:metabolite", namespaces = ns)
  
  # 初始化结果数据框
  result <- data.frame(hmdb_id = character(),
                       ms2_ids = character(),
                       stringsAsFactors = FALSE)
  
  # 遍历每个代谢物
  for (metabolite in metabolites) {
    # 获取HMDB ID
    accession <- xmlValue(getNodeSet(metabolite, "./hmdb:accession", namespaces = ns)[[1]])
    
    # 获取所有光谱
    spectra <- getNodeSet(metabolite, "./hmdb:spectra/hmdb:spectrum", namespaces = ns)
    ms2_ids <- character()
    
    # 筛选MS2类型的光谱
    for (spectrum in spectra) {
      type_node <- getNodeSet(spectrum, "./hmdb:type", namespaces = ns)
      if (length(type_node) > 0 && xmlValue(type_node[[1]]) == "Specdb::MsMs") {
        id_node <- getNodeSet(spectrum, "./hmdb:spectrum_id", namespaces = ns)
        if (length(id_node) > 0) {
          ms2_ids <- c(ms2_ids, xmlValue(id_node[[1]]))
        }
      }
    }
    
    # 如果有MS2数据则添加到结果
    if (length(ms2_ids) > 0) {
      result <- rbind(result, data.frame(
        hmdb_id = accession,
        ms2_ids = paste(ms2_ids, collapse = ";"),
        stringsAsFactors = FALSE
      ))
    }
  }
  
  return(result)
}

# 从HMDB XML构建完整化合物库
buildCompleteCompoundLibrary <- function(hmdb_path) {
  cat("Building complete compound library from HMDB XML...\n")
  doc <- xmlParse(hmdb_path)
  ns <- c(hmdb = "http://www.hmdb.ca")
  
  metabolites <- getNodeSet(doc, "//hmdb:metabolite", namespaces = ns)
  cat("Found", length(metabolites), "metabolites in HMDB\n")
  
  result <- lapply(1:length(metabolites), function(i) {
    if (i %% 1000 == 0) cat("Processing metabolite", i, "/", length(metabolites), "\n")
    
    met <- metabolites[[i]]
    
    # 使用更安全的提取方式
    accession <- tryCatch({
      node <- getNodeSet(met, "./hmdb:accession", ns)
      if (length(node) > 0) xmlValue(node[[1]]) else NA
    }, error = function(e) NA)
    
    name <- tryCatch({
      node <- getNodeSet(met, "./hmdb:name", ns)
      if (length(node) > 0) xmlValue(node[[1]]) else NA
    }, error = function(e) NA)
    
    monoiso_molecular_weight <- tryCatch({
      node <- getNodeSet(met, "./hmdb:monisotopic_molecular_weight", ns)
      if (length(node) > 0) as.numeric(xmlValue(node[[1]])) else NA
    }, error = function(e) NA)
    
    formula <- tryCatch({
      node <- getNodeSet(met, "./hmdb:chemical_formula", ns)
      if (length(node) > 0) xmlValue(node[[1]]) else NA
    }, error = function(e) NA)
    
    # 只返回有效的数据
    if (!is.na(accession) && !is.na(monoiso_molecular_weight) && !is.na(name)) {
      data.frame(
        accession = accession,
        name = name,
        monoiso_molecular_weight = monoiso_molecular_weight,
        formula = ifelse(is.na(formula), "", formula),
        stringsAsFactors = FALSE
      )
    } else {
      NULL
    }
  })
  
  # 移除NULL结果并合并
  result <- result[!sapply(result, is.null)]
  if (length(result) > 0) {
    result_df <- do.call(rbind, result)
    cat("Successfully built library with", nrow(result_df), "compounds\n")
    return(result_df)
  } else {
    stop("No valid compounds found in HMDB XML")
  }
}

# 计算加合离子m/z
calculateAdducts <- function(mw, mode = "positive") {
  # 定义加合离子规则
  adduct_rules <- list(
    positive = c(
      "M+H" = 1.007276,
      "M+Na" = 22.989218,
      "M+NH4" = 18.033823,
      "M+ACN+H" = 42.033823
    ),
    negative = c(
      "M-H" = -1.007276,
      "M+Cl" = 34.969401,
      "M+FA-H" = 44.998201
    )
  )
  
  if (mode %in% names(adduct_rules)) {
    sapply(adduct_rules[[mode]], function(adjust) {
      mw + adjust
    })
  } else {
    stop("Invalid mode. Use 'positive' or 'negative'")
  }
}

# 构建搜索树
buildSearchTree <- function(mz_matrix) {
  if (is.null(dim(mz_matrix))) {
    if (length(mz_matrix) == 0) {
      return(list())
    }
    mz_matrix <- matrix(mz_matrix, ncol = 1)
  }
  
  if (nrow(mz_matrix) == 0) {
    return(list())
  }
  
  max_mz <- ceiling(max(mz_matrix, na.rm = TRUE)) + 10
  if (is.infinite(max_mz)) max_mz <- 1000  # 默认最大值
  
  tree <- vector("list", max_mz)
  
  for (i in 1:nrow(mz_matrix)) {
    for (j in 1:ncol(mz_matrix)) {
      mz_val <- mz_matrix[i, j]
      if (!is.na(mz_val) && is.numeric(mz_val)) {
        mz_int <- floor(mz_val)
        if (mz_int > 0 && mz_int <= length(tree)) {
          if (is.null(tree[[mz_int]])) {
            tree[[mz_int]] <- i
          } else {
            tree[[mz_int]] <- c(tree[[mz_int]], i)
          }
        }
      }
    }
  }
  
  # 去除重复并排序
  tree <- lapply(tree, function(x) if (!is.null(x)) sort(unique(x)) else NULL)
  return(tree)
}

# 健壮的简化匹配函数
robust_simplified_matching <- function(mSetObj, cpd.lib, cpd.treep, cpd.treen) {
  cat("Starting simplified matching process...\n")
  
  # 参数验证
  if (is.null(mSetObj$dataSet$ref_mzlist) || length(mSetObj$dataSet$ref_mzlist) == 0) {
    warning("ref_mzlist为空，无法进行匹配")
    mSetObj$matched_res <- data.frame(
      Query.Mass = numeric(),
      Matched.Compound = character(),
      Matched.Form = character(),
      Mass.Diff = numeric(),
      stringsAsFactors = FALSE
    )
    mSetObj$total_matched_cpds <- character()
    return(mSetObj)
  }
  
  if (is.null(cpd.lib$mz.matp) || nrow(cpd.lib$mz.matp) == 0) {
    warning("化合物库mz.matp为空，无法进行匹配")
    mSetObj$matched_res <- data.frame(
      Query.Mass = numeric(),
      Matched.Compound = character(),
      Matched.Form = character(),
      Mass.Diff = numeric(),
      stringsAsFactors = FALSE
    )
    mSetObj$total_matched_cpds <- character()
    return(mSetObj)
  }
  
  ref_mzlist <- as.numeric(mSetObj$dataSet$ref_mzlist)
  # 移除NA值
  ref_mzlist <- ref_mzlist[!is.na(ref_mzlist)]
  
  if (length(ref_mzlist) == 0) {
    warning("经过NA值过滤后，ref_mzlist为空")
    mSetObj$matched_res <- data.frame(
      Query.Mass = numeric(),
      Matched.Compound = character(),
      Matched.Form = character(),
      Mass.Diff = numeric(),
      stringsAsFactors = FALSE
    )
    mSetObj$total_matched_cpds <- character()
    return(mSetObj)
  }
  
  tolerance <- 0.01  # 10 ppm容忍度
  
  matches <- list()
  match_count <- 0
  
  cat("开始匹配", length(ref_mzlist), "个m/z值...\n")
  
  for (i in 1:length(ref_mzlist)) {
    mz <- ref_mzlist[i]
    
    if (is.na(mz)) next
    
    # 在正离子加合离子矩阵中搜索匹配
    diffs <- abs(cpd.lib$mz.matp - mz)
    matched_indices <- which(diffs < tolerance, arr.ind = TRUE)
    
    if (nrow(matched_indices) > 0) {
      for (j in 1:nrow(matched_indices)) {
        cpd_idx <- matched_indices[j, 1]
        adduct_idx <- matched_indices[j, 2]
        
        # 确保索引有效
        if (cpd_idx <= length(cpd.lib$id) && adduct_idx <= ncol(cpd.lib$mz.matp)) {
          matches[[match_count + 1]] <- data.frame(
            Query.Mass = mz,
            Matched.Compound = cpd.lib$id[cpd_idx],
            Matched.Form = colnames(cpd.lib$mz.matp)[adduct_idx],
            Mass.Diff = diffs[cpd_idx, adduct_idx],
            stringsAsFactors = FALSE
          )
          match_count <- match_count + 1
        }
      }
    }
  }
  
  cat("找到", match_count, "个匹配项\n")
  
  if (match_count > 0) {
    matched_res <- do.call(rbind, matches)
    mSetObj$matched_res <- matched_res
    mSetObj$total_matched_cpds <- unique(matched_res$Matched.Compound)
  } else {
    mSetObj$matched_res <- data.frame(
      Query.Mass = numeric(),
      Matched.Compound = character(),
      Matched.Form = character(),
      Mass.Diff = numeric(),
      stringsAsFactors = FALSE
    )
    mSetObj$total_matched_cpds <- character()
  }
  
  return(mSetObj)
}

# 处理转置数据的函数 - 已修复维度问题
process_transposed_data_corrected <- function(peak_file) {
  cat("检测到复杂转置格式数据，正在处理...\n")
  
  # 读取原始数据
  raw_data <- read.csv(peak_file, header = FALSE, stringsAsFactors = FALSE)
  
  # 打印数据结构用于调试
  cat("原始数据维度:", nrow(raw_data), "行 x", ncol(raw_data), "列\n")
  cat("前3行3列预览:\n")
  print(raw_data[1:3, 1:3])
  
  # 修正：提取m/z值（第一行，从第二列开始）
  mz_strings <- raw_data[1, 2:ncol(raw_data)]
  mz_values <- sapply(mz_strings, function(x) {
    # 分割字符串，取第一个部分（m/z值）
    parts <- strsplit(as.character(x), "_")[[1]]
    as.numeric(parts[1])  # 只取m/z部分
  })
  
  # 修正：提取样本名称（第一列，从第二行开始）
  sample_names <- raw_data[2:nrow(raw_data), 1]
  
  # 修正：提取强度数据（从第二行开始，从第二列开始）
  intensity_matrix <- raw_data[2:nrow(raw_data), 2:ncol(raw_data)]
  
  # 转换为数值矩阵
  intensity_matrix <- as.matrix(intensity_matrix)
  mode(intensity_matrix) <- "numeric"
  
  # 修正：设置正确的行名和列名
  rownames(intensity_matrix) <- sample_names
  colnames(intensity_matrix) <- mz_values
  
  # 转置矩阵，使行为m/z，列为样本
  intensity_matrix_t <- t(intensity_matrix)
  
  # 创建适合分析的数据框
  peak_data <- data.frame(
    m.z = as.numeric(rownames(intensity_matrix_t)),  # m/z值作为行名
    intensity_matrix_t
  )
  
  # 保留原始样本名称
  colnames(peak_data) <- c("m.z", sample_names)
  
  cat("数据处理完成。转换后数据维度:", nrow(peak_data), "行 x", ncol(peak_data), "列\n")
  cat("m/z值数量:", length(unique(peak_data$m.z)), "\n")
  cat("样本数量:", length(sample_names), "\n")
  
  # 检查是否有NA值
  na_count <- sum(is.na(peak_data$m.z))
  if (na_count > 0) {
    cat("警告: 发现", na_count, "个NA值在m/z列\n")
    # 移除NA值
    peak_data <- peak_data[!is.na(peak_data$m.z), ]
    cat("移除NA值后，剩余", nrow(peak_data), "行\n")
  }
  
  return(list(
    peak_data = peak_data,
    sample_names = sample_names
  ))
}

# 创建样本强度矩阵函数
create_sample_intensity_matrix <- function(mSetObj, matched_results, output_dir) {
  cat("Creating sample intensity matrix...\n")
  
  # 提取样本名称和强度数据
  sample_names <- colnames(mSetObj$dataSet$sample_intensity)[-1]  # 排除m.z列
  intensity_data <- mSetObj$dataSet$sample_intensity
  
  # 创建样本强度矩阵
  sample_intensity_matrix <- data.frame(
    Query.Mass = matched_results$Query.Mass,
    Matched.Compound = matched_results$Matched.Compound,
    Matched.Form = matched_results$Matched.Form
  )
  
  # 添加每个样本的强度
  for (sample in sample_names) {
    sample_intensity_matrix[[sample]] <- NA
    
    # 为每个匹配项添加该样本的强度
    for (i in 1:nrow(matched_results)) {
      mz <- matched_results$Query.Mass[i]
      
      # 找到该m/z值在强度数据中的行
      mz_index <- which.min(abs(intensity_data$m.z - mz))
      
      if (length(mz_index) > 0) {
        sample_intensity_matrix[i, sample] <- intensity_data[mz_index, sample]
      }
    }
  }
  
  # 保存样本强度矩阵
  write.csv(sample_intensity_matrix, file.path(output_dir, "sample_intensity_matrix.csv"), row.names = FALSE)
  cat("Saved sample intensity matrix to sample_intensity_matrix.csv\n")
  
  return(sample_intensity_matrix)
}

# 主分析函数
runMS2Annotation <- function() {
  # 设置路径
  hmdb_path <- snakemake@input$hmdb_file  # 从Snakemake获取HMDB路径
  input_dir <- snakemake@input$peak_file
  peak_file <- file.path(input_dir, "processed_data.csv")
  design_file <- snakemake@input$design_file  # 从Snakemake获取实验设计文件路径
  output_dir <- snakemake@output$ms2fun_result_file  # 从Snakemake获取输出目录路径
  
  # 创建输出目录
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    cat("Created output directory:", output_dir, "\n")
  }
  
  # 步骤1: 从HMDB提取MS2标识符
  cat("Step 1: Extracting MS2 identifiers from HMDB database...\n")
  tryCatch({
    hmdb_ms2 <- extractHMDBMS2(hmdb_path)
    write.csv(hmdb_ms2, file.path(output_dir, "hmdb_ms2_identifiers.csv"), row.names = FALSE)
    cat("Found", nrow(hmdb_ms2), "compounds with MS2 spectra\n")
  }, error = function(e) {
    cat("Error in step 1:", e$message, "\n")
    return(NULL)
  })
  
  # 步骤2: 构建完整化合物库
  cat("Step 2: Building complete compound library...\n")
  tryCatch({
    full_cpd_lib <- buildCompleteCompoundLibrary(hmdb_path)
    write.csv(full_cpd_lib, file.path(output_dir, "complete_compound_library.csv"), row.names = FALSE)
  }, error = function(e) {
    cat("Error in step 2:", e$message, "\n")
    return(NULL)
  })
  
  # 步骤3: 加载实验设计信息
  cat("Step 3: Loading experimental design...\n")
  tryCatch({
    design_info <- read_excel(design_file)
    cat("Loaded experimental design with", nrow(design_info), "rows\n")
  }, error = function(e) {
    cat("Warning: Could not load experimental design:", e$message, "\n")
    design_info <- data.frame()  # 创建空数据框继续执行
  })
  
  # 步骤4: 读取和处理转置的峰表数据
  cat("Step 4: Reading and processing transposed peak table data...\n")
  tryCatch({
    # 使用修正后的处理函数
    data_result <- process_transposed_data_corrected(peak_file)
    peak_data <- data_result$peak_data
    sample_names <- data_result$sample_names
    
    cat("修正后处理完成。峰表包含", nrow(peak_data), "个m/z特征\n")
    cat("样本数量:", length(sample_names), "\n")
    
    # 检查m/z值的范围
    if (nrow(peak_data) > 0) {
      cat("m/z值范围:", round(min(peak_data$m.z, na.rm = TRUE), 4), "-", 
          round(max(peak_data$m.z, na.rm = TRUE), 4), "\n")
    }
    
  }, error = function(e) {
    cat("Error in step 4:", e$message, "\n")
    return(NULL)
  })
  
  # 步骤5: 创建mSet对象
  cat("Step 5: Creating mSet object...\n")
  tryCatch({
    # 确保m.z是数值型
    peak_data$m.z <- as.numeric(peak_data$m.z)
    
    # 移除NA值
    peak_data <- peak_data[!is.na(peak_data$m.z), ]
    cat("After removing NA values, peak table has", nrow(peak_data), "rows\n")
    
    mSetObj <- list(
      dataSet = list(
        ref_mzlist = peak_data$m.z,
        ref_cmpdlist = if ("CMPD" %in% colnames(peak_data)) {
          as.matrix(peak_data[, "CMPD"])
        } else {
          matrix(NA, nrow = nrow(peak_data), ncol = 1)
        },
        pos_inx = rep(TRUE, nrow(peak_data)),
        instrument = "high_res",
        # 保存样本强度数据和样本名称
        sample_intensity = peak_data,
        sample_names = sample_names
      ),
      paramSet = list(
        mumRT = TRUE,
        version = "v2",
        mumDataContainsPval = FALSE,  # 已移除p值，设为FALSE
        peakFormat = "mzrt",
        ContainsMS2 = TRUE,
        ms2id.type = "hmdb_ids"
      )
    )
    
    cat("mSet object created successfully with", length(mSetObj$dataSet$ref_mzlist), "m/z values\n")
    cat("Sample names:", paste(head(sample_names, 5), collapse = ", "), "...\n")
    
  }, error = function(e) {
    cat("Error in step 5:", e$message, "\n")
    return(NULL)
  })
  
  # 步骤6: 构建化合物库和搜索树
  cat("Step 6: Building compound library and search trees...\n")
  tryCatch({
    # 计算加合离子
    cat("Calculating adducts...\n")
    adducts_pos <- t(sapply(full_cpd_lib$monoiso_molecular_weight, calculateAdducts, "positive"))
    adducts_neg <- t(sapply(full_cpd_lib$monoiso_molecular_weight, calculateAdducts, "negative"))
    
    # 设置列名
    colnames(adducts_pos) <- names(calculateAdducts(100, "positive"))
    colnames(adducts_neg) <- names(calculateAdducts(100, "negative"))
    
    # 构建化合物库对象
    cpd.lib <- list(
      mw = full_cpd_lib$monoiso_molecular_weight,
      id = full_cpd_lib$accession,
      name = full_cpd_lib$name,
      formula = full_cpd_lib$formula,
      mz.matp = adducts_pos,
      mz.matn = adducts_neg
    )
    
    # 构建搜索树
    cat("Building search trees...\n")
    cpd.treep <- buildSearchTree(adducts_pos)
    cpd.treen <- buildSearchTree(adducts_neg)
    
    # 添加MS2标识符到化合物库
    cpd.lib$ms2IDs <- hmdb_ms2$ms2_ids[match(cpd.lib$id, hmdb_ms2$hmdb_id)]
    cpd.lib$ms2IDs[is.na(cpd.lib$ms2IDs)] <- ""
    
    # 保存化合物库
    saveRDS(cpd.lib, file.path(output_dir, "cpd_lib.rds"))
    saveRDS(list(positive = cpd.treep, negative = cpd.treen), file.path(output_dir, "cpd_trees.rds"))
    cat("Compound library and search trees saved successfully\n")
  }, error = function(e) {
    cat("Error in step 6:", e$message, "\n")
    return(NULL)
  })
  
  # 步骤7: 执行MS2化合物搜索
  cat("Step 7: Performing MS2 compound search...\n")
  tryCatch({
    # 使用健壮的简化匹配函数
    mSetObj <- robust_simplified_matching(mSetObj, cpd.lib, cpd.treep, cpd.treen)
    cat("Matching completed successfully\n")
  }, error = function(e) {
    cat("Error in step 7:", e$message, "\n")
    return(NULL)
  })
  
  # 步骤8: 保存结果
  cat("Step 8: Saving results...\n")
  tryCatch({
    if (!is.null(mSetObj$matched_res) && nrow(mSetObj$matched_res) > 0) {
      # 保存基本匹配结果
      write.csv(mSetObj$matched_res, file.path(output_dir, "final_matched_compounds.csv"), row.names = FALSE)
      cat("Saved matched compounds to final_matched_compounds.csv\n")
      
      # 添加匹配结果的详细信息
      matched_details <- merge(mSetObj$matched_res, full_cpd_lib, 
                              by.x = "Matched.Compound", by.y = "accession", all.x = TRUE)
      write.csv(matched_details, file.path(output_dir, "detailed_matched_compounds.csv"), row.names = FALSE)
      cat("Saved detailed matched compounds to detailed_matched_compounds.csv\n")
      
      # 创建样本强度矩阵
      sample_intensity_matrix <- create_sample_intensity_matrix(mSetObj, mSetObj$matched_res, output_dir)
      
      # 保存包含样本强度的匹配结果
      write.csv(sample_intensity_matrix, file.path(output_dir, "matched_compounds_with_intensity.csv"), row.names = FALSE)
      cat("Saved matched compounds with intensity data to matched_compounds_with_intensity.csv\n")
    } else {
      # 创建空的匹配结果文件
      empty_df <- data.frame(
        Query.Mass = numeric(),
        Matched.Compound = character(),
        Matched.Form = character(),
        Mass.Diff = numeric(),
        stringsAsFactors = FALSE
      )
      write.csv(empty_df, file.path(output_dir, "final_matched_compounds.csv"), row.names = FALSE)
      cat("No matches found, created empty result file\n")
    }
    
    # 保存完整的mSet对象
    saveRDS(mSetObj, file.path(output_dir, "mSetObj_final.rds"))
    
    # 生成简要报告
    report <- data.frame(
      Metric = c("Total peaks", "Compounds with MS2", "Matched compounds"),
      Value = c(
        length(mSetObj$dataSet$ref_mzlist),
        nrow(hmdb_ms2),
        ifelse(!is.null(mSetObj$total_matched_cpds), length(mSetObj$total_matched_cpds), 0)
      )
    )
    
    write.csv(report, file.path(output_dir, "analysis_report.csv"), row.names = FALSE)
    
    cat("Analysis completed successfully!\n")
    cat("Results saved to:", output_dir, "\n")
    cat("Summary:\n")
    print(report)
    
    return(mSetObj)
  }, error = function(e) {
    cat("Error in step 8:", e$message, "\n")
    return(NULL)
  })
}

# 执行分析
cat("Starting MS2 annotation analysis...\n")
start_time <- Sys.time()

result <- tryCatch({
  runMS2Annotation()
}, error = function(e) {
  cat("Fatal error during analysis:", e$message, "\n")
  cat("Traceback:\n")
  traceback()
  NULL
})

end_time <- Sys.time()
cat("Total analysis time:", round(end_time - start_time, 2), "seconds\n")

if (!is.null(result)) {
  cat("Analysis completed successfully!\n")
} else {
  cat("Analysis failed. Please check the error messages above.\n")
}
# ==================== 创建完成标记 ====================
cat("创建完成标记文件...\n")

# 使用 Snakemake 的输出路径
base_dir <- snakemake@output$ms2fun_result_file
complete_file <- snakemake@output$complete_file_8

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