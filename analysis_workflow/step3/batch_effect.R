#!/usr/bin/env Rscript

# 设置CRAN镜像为清华镜像
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))

# 函数：安装和加载必要的包
install_and_load_packages <- function(packages) {
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      cat("正在安装包:", pkg, "\n")
      install.packages(pkg, repos = "https://cloud.r-project.org/")
    }
    library(pkg, character.only = TRUE)
    cat("成功加载包:", pkg, "\n")
  }
}

# 定义需要的包列表
required_packages <- c("readxl", "dplyr", "tidyr", "sva", "tibble", "ggplot2", "reshape2", "corrplot", "ggfortify")

# 安装和加载所有必需的包
cat("正在检查并安装必要的R包...\n")
install_and_load_packages(required_packages)
cat("所有包加载完成！\n")

##############################################
### 修正的批次效应校正流程 - 使用ComBat ###
##############################################

# 主函数：执行完整的批次效应校正流程
perform_batch_correction <- function(data_path, 
                                     design_path, 
                                     output_dir = snakemake@output$batch_result_file, 
                                     output_prefix = snakemake@input$output_prefix, 
                                     method = snakemake@params$method) {
  # 确保输出目录存在
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    cat("创建输出目录：", output_dir, "\n")
  }
  
  # 1. 数据准备
  cat("准备数据...\n")
  prepared_data <- prepare_urine_metabolomics_data(data_path, design_path)
  
  # 2. 执行批次校正
  cat("执行", method, "批次校正...\n")
  corrected_data <- perform_combat_correction(
    prepared_data$data,
    prepared_data$batch,
    prepared_data$class
  )
  
  # 3. PCA评估
  cat("评估校正效果...\n")
  evaluate_with_pca(
    prepared_data$data,
    corrected_data,
    prepared_data$batch,
    prepared_data$class,
    method,
    output_dir,
    output_prefix
  )
  
  # 返回结果
  return(list(
    original_data = prepared_data$data,
    corrected_data = corrected_data,
    meta_data = prepared_data[c("class", "batch", "order")]
  ))
}

# 数据准备函数 - 根据图片格式修正
prepare_urine_metabolomics_data <- function(data_path, design_path) {
  # 修正的数据读取方式：第一行是mz值，第一列是样本名
  cat("读取数据文件:", data_path, "\n")
  
  # 读取原始CSV文件
  dat_raw <- read.csv(data_path, header = FALSE, stringsAsFactors = FALSE, check.names = FALSE)
  
  cat("原始数据维度:", dim(dat_raw), "\n")
  cat("前几行数据预览:\n")
  print(head(dat_raw[, 1:6]))
  
  # 提取第一行作为列名（mz值）
  mz_values <- as.character(dat_raw[1, -1])  # 排除第一列（空或标签）
  
  # 提取第一列作为行名（样本名），从第二行开始
  sample_names <- as.character(dat_raw[-1, 1])
  
  # 检查样本名是否唯一
  if (any(duplicated(sample_names))) {
    cat("警告：样本名有重复，正在修复...\n")
    sample_names <- make.unique(sample_names)
  }
  
  # 提取数值数据（从第二行第二列开始）
  numeric_data <- dat_raw[-1, -1]
  
  # 转换为数值矩阵
  sample_data <- as.matrix(numeric_data)
  mode(sample_data) <- "numeric"
  
  # 设置行名和列名
  rownames(sample_data) <- sample_names
  colnames(sample_data) <- mz_values
  
  cat("处理后的数据维度:", dim(sample_data), "\n")
  cat("样本数量:", nrow(sample_data), "\n")
  cat("特征数量（mz值）:", ncol(sample_data), "\n")
  cat("样本名示例:", head(rownames(sample_data)), "\n")
  cat("mz值示例:", head(colnames(sample_data)), "\n")
  
  # 读取实验设计表
  cat("读取实验设计表:", design_path, "\n")
  design <- read_excel(design_path)
  
  # 检查必要的列是否存在
  required_cols <- c("Sample_Type", "Batch", "Analysis_Order")
  if (!all(required_cols %in% colnames(design))) {
    missing_cols <- setdiff(required_cols, colnames(design))
    stop("错误：实验设计表中缺少必要的列：", paste(missing_cols, collapse = ", "))
  }
  
  # 检查QC样本标识
  has_qc_samples <- any(design$Sample_Type == "Study Pool", na.rm = TRUE)
  if (!has_qc_samples) {
  warning("警告：实验设计中未找到QC样本！将跳过QC相关的分析步骤")
  # 设置标志，后续代码可以根据这个标志调整行为
  use_qc <- FALSE
  } else {
  use_qc <- TRUE
  cat("找到QC样本，将进行QC相关分析\n")
  }
  
  # 提取样本名
  smpl.nms <- rownames(sample_data)
  
  # 查找样本ID列
  sample_id_col <- NULL
  possible_id_cols <- c("SampleID", "sample_id", "Sample", "sample", "ID")
  for (col in possible_id_cols) {
    if (col %in% colnames(design)) {
      sample_id_col <- col
      break
    }
  }
  
  if (is.null(sample_id_col)) {
    stop("错误：实验设计表中找不到样本ID列！")
  }
  
  cat("使用样本ID列:", sample_id_col, "\n")
  
  # 匹配样本
  meta.idx <- match(smpl.nms, design[[sample_id_col]])
  
  # 验证匹配
  if (any(is.na(meta.idx))) {
    missing_samples <- smpl.nms[is.na(meta.idx)]
    cat("警告：以下样本在实验设计表中找不到匹配：", paste(missing_samples, collapse = ", "), "\n")
    cat("尝试模糊匹配样本名...\n")
    
    # 尝试匹配基本样本名（去除可能的后缀）
    base_names <- gsub("_[0-9]+$", "", smpl.nms)  # 去除末尾的数字后缀
    meta.idx <- match(base_names, design[[sample_id_col]])
    
    if (any(is.na(meta.idx))) {
      missing_samples <- smpl.nms[is.na(meta.idx)]
      stop(paste("以下样本在实验设计表中仍然找不到匹配：", paste(missing_samples, collapse = ", ")))
    }
  }
  
  # 提取关键信息
  cls.nms <- factor(design$Sample_Type[meta.idx])
  batch.nms <- factor(design$Batch[meta.idx])
  order.nms <- as.numeric(as.character(design$Analysis_Order[meta.idx]))
  
  # 处理NA值
  cls.nms[is.na(cls.nms)] <- "Unknown"
  batch.nms[is.na(batch.nms)] <- "Batch_Unknown"
  order.nms[is.na(order.nms)] <- 9999
  
  cat("分组统计:\n")
  print(table(cls.nms))
  cat("批次统计:\n")
  print(table(batch.nms))
  cat("分析顺序范围:", range(order.nms, na.rm = TRUE), "\n")
  
  return(list(
    data = sample_data,
    class = cls.nms,
    batch = batch.nms,
    order = order.nms
  ))
}

# ComBat批次校正函数
perform_combat_correction <- function(data, batch, class = NULL, has_qc_samples = TRUE) {
  cat("执行ComBat批次校正...\n")
  
  # 检查数据质量
  na_count <- sum(is.na(data))
  if (na_count > 0) {
    cat("警告：数据中有", na_count, "个缺失值，将用特征中值填充\n")
    data <- apply(data, 2, function(x) {
      x[is.na(x)] <- median(x, na.rm = TRUE)
      return(x)
    })
  }
  
  # 检查批次数量
  if (length(unique(batch)) < 2) {
    cat("警告：只有一个批次，无法进行ComBat校正，返回原始数据\n")
    return(data)
  }
  
  # 创建模型矩阵（根据是否有QC样本调整策略）
  if (!is.null(class) && length(unique(class)) > 1) {
    if (has_qc_samples) {
      mod <- model.matrix(~class)
      cat("使用生物学分组信息进行ComBat校正\n")
    } else {
      cat("警告：无QC样本，使用简化模型进行ComBat校正\n")
      mod <- model.matrix(~1, data = data.frame(batch))
    }
  } else {
    mod <- model.matrix(~1, data = data.frame(batch))
    cat("使用仅截距模型进行ComBat校正\n")
  }
  
  # 执行ComBat
  tryCatch({
    # 转置数据以适应ComBat输入格式
    corrected <- sva::ComBat(dat = t(data), batch = batch, mod = mod, par.prior = TRUE)
    
    # 转置回来
    corrected_data <- t(corrected)
    
    cat("ComBat校正完成\n")
    return(corrected_data)
    
  }, error = function(e) {
    cat("ComBat校正失败:", e$message, "\n")
    cat("返回原始数据\n")
    return(data)
  })
}

# PCA评估函数
evaluate_with_pca <- function(original_data, corrected_data, batch_info, class_info, method, output_dir, output_prefix, has_qc_samples = TRUE) {
  # 确保输出目录存在
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  # 函数：执行PCA并绘图
  plot_pca <- function(data, title, batch, class) {
    # 移除常数列
    data <- data[, apply(data, 2, sd, na.rm = TRUE) > 0]
    
    pca_result <- prcomp(data, scale. = TRUE)
    var_explained <- summary(pca_result)$importance[2, 1:2] * 100
    
    # 创建颜色方案
    batch_colors <- rainbow(length(unique(batch)))
    names(batch_colors) <- unique(batch)
    
    # 生成文件名
    file_path <- file.path(output_dir, paste0(output_prefix, "_", title, ".png"))
    cat("生成PCA图：", file_path, "\n")
    
    # 绘图
    png(file_path, width = 1000, height = 800)
    par(mfrow = c(1, 2))
    
    # 按批次着色
    plot(pca_result$x[, 1], pca_result$x[, 2],
         col = batch_colors[as.character(batch)],
         pch = 19, cex = 1.5,
         xlab = paste0("PC1 (", round(var_explained[1], 1), "%)"),
         ylab = paste0("PC2 (", round(var_explained[2], 1), "%)"),
         main = paste(title, "- 按批次"))
    
    legend("topright", legend = names(batch_colors), 
           fill = batch_colors, title = "Batch")
    
    # 按生物学分组着色（如果存在）
    if (length(unique(class)) > 1) {
      group_colors <- rainbow(length(unique(class)))
      names(group_colors) <- unique(class)
      
      plot(pca_result$x[, 1], pca_result$x[, 2],
           col = group_colors[as.character(class)],
           pch = 19, cex = 1.5,
           xlab = paste0("PC1 (", round(var_explained[1], 1), "%)"),
           ylab = paste0("PC2 (", round(var_explained[2], 1), "%)"),
           main = paste(title, "- 按生物学分组"))
      
      legend("topright", legend = names(group_colors), 
             fill = group_colors, title = "Group")
    }
    
    dev.off()
    
    return(pca_result)
  }
  
  # 生成PCA图
  cat("正在生成原始数据PCA图...\n")
  pca_original <- plot_pca(original_data, "PCA_Original", batch_info, class_info)
  
  cat("正在生成校正后数据PCA图...\n")
  pca_corrected <- plot_pca(corrected_data, paste0("PCA_", method, "_Corrected"), batch_info, class_info)
  
  # 保存校正后的数据
  corrected_file <- file.path(output_dir, "processed_data.csv")
  write.csv(corrected_data, corrected_file)
  cat("校正后数据已保存：", corrected_file, "\n")
  
  # 计算QC样本CV变化（仅在存在QC样本时）
  if (has_qc_samples) {
    qc_idx <- which(class_info == "Study Pool")
    if (length(qc_idx) > 0) {
      cv_original <- apply(original_data[qc_idx, ], 2, function(x) sd(x, na.rm = TRUE)/mean(x, na.rm = TRUE))
      cv_corrected <- apply(corrected_data[qc_idx, ], 2, function(x) sd(x, na.rm = TRUE)/mean(x, na.rm = TRUE))
      
      cv_df <- data.frame(
        Feature = colnames(original_data),
        CV_Original = cv_original,
        CV_Corrected = cv_corrected
      )
      
      cv_file <- file.path(output_dir, paste0(output_prefix, "_CV_Comparison.csv"))
      write.csv(cv_df, cv_file, row.names = FALSE)
      
      # 计算平均CV变化
      avg_cv_original <- mean(cv_original, na.rm = TRUE)
      avg_cv_corrected <- mean(cv_corrected, na.rm = TRUE)
      
      cat("QC样本平均CV变化：", round(avg_cv_original, 3), "→", round(avg_cv_corrected, 3), "\n")
    } else {
      cat("警告：虽然标记有QC样本，但未找到具体QC样本行\n")
    }
  } else {
    cat("信息：无QC样本，跳过QC样本CV变化计算\n")
  }
  
  cat("批次校正评估完成！结果保存在：", output_dir, "\n")
}

##############################################
### 执行批次校正 ###
##############################################

# 设置路径
input_dir <- snakemake@input$batch_file
data_path <- file.path(input_dir, "pqn_normalized_data.csv")
design_path <- snakemake@input$design_file  # 从Snakemake获取设计文件路径
output_dir <- snakemake@output$batch_result_file  # 从Snakemake获取输出目录
output_prefix <- snakemake@input$output_prefix  # 从Snakemake获取输出前缀

cat("开始执行批次效应校正...\n")
cat("数据路径:", data_path, "\n")
cat("设计表路径:", design_path, "\n")
cat("输出目录:", output_dir, "\n")

# 执行批次校正
results <- perform_batch_correction(data_path, design_path, output_dir, output_prefix)

cat("\n##### 分析完成 #####\n")
cat("结果保存在：", output_dir, "\n")
cat("校正后的数据文件：", file.path(output_dir, paste0(output_prefix, "_ComBat_Corrected.csv")), "\n")
cat("PCA图已生成，请检查批次效应校正效果。\n")
# ==================== 创建完成标记 ====================
cat("创建完成标记文件...\n")

# 使用 Snakemake 的输出路径
base_dir <- snakemake@output$batch_result_file
complete_file <- snakemake@output$complete_file_7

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