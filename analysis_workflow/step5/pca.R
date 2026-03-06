# ====================================================
# 自动安装缺失包
# ====================================================
install_if_missing <- function(packages) {
  for (pkg in packages) {
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      message("安装缺失包: ", pkg)
      install.packages(pkg, repos = "https://cloud.r-project.org")
      library(pkg, character.only = TRUE)
    }
  }
}

# 列出所有需要的包
required_packages <- c(
  "ggplot2", "GGally", "grid", "Cairo", "vegan", 
  "dplyr", "readxl", "tidyr", "forcats"
)

# 安装并加载所有需要的包
install_if_missing(required_packages)

# ====================================================
# 数据准备函数：读取并整合三个文件
# ====================================================
prepare_pca_data <- function(intensity_path, details_path, design_path, compound_info_path) {
  # 读取代谢物得分数据（图一）- 这个可能不需要用于PCA
  metabolite_scores <- read.csv(intensity_path, stringsAsFactors = FALSE)
  
  # 读取样本强度数据（图二）- 包含样本强度值
  sample_intensity_data <- read.csv(details_path, stringsAsFactors = FALSE)
  
  # 读取化合物详细信息（图三）- 包含Mass.Diff等匹配信息
  compound_info <- read.csv(compound_info_path, stringsAsFactors = FALSE)
  
  # 读取实验设计表
  design_data <- read_excel(design_path)
  
  # 处理实验设计表中的NA值
  design_data <- design_data %>%
    mutate(
      across(where(is.character), ~replace_na(., "Unspecified")),
      across(where(is.factor), ~fct_explicit_na(., "Unspecified"))
    )
  
  # 调试信息：查看数据结构
  message("代谢物得分数据维度: ", nrow(metabolite_scores), " 行, ", ncol(metabolite_scores), " 列")
  message("样本强度数据维度: ", nrow(sample_intensity_data), " 行, ", ncol(sample_intensity_data), " 列")
  message("化合物信息维度: ", nrow(compound_info), " 行, ", ncol(compound_info), " 列")
  
  # 识别样本强度数据中的样本列
  sample_cols <- colnames(sample_intensity_data)
  # 排除已知的标识列
  id_cols <- c("Query.Mass", "Matched.Compound", "Matched_Compound", "Matched.Form", "Matched_Form")
  sample_intensity_cols <- sample_cols[!sample_cols %in% id_cols]
  
  message("识别到的样本强度列: ", paste(sample_intensity_cols, collapse = ", "))
  
  # 处理重复化合物 - 保留最佳匹配（最小Mass.Diff）
  # 首先检查Mass.Diff列是否存在
  if (!"Mass.Diff" %in% colnames(compound_info)) {
    stop("化合物信息中未找到Mass.Diff列")
  }
  
  best_matches <- compound_info %>%
    group_by(Query.Mass) %>%
    arrange(Mass.Diff) %>%
    slice(1) %>%
    ungroup()
  
  # 调试：检查列名匹配
  message("样本强度数据列名: ", paste(colnames(sample_intensity_data), collapse = ", "))
  message("化合物信息列名: ", paste(colnames(compound_info), collapse = ", "))
  
  # 检查样本强度数据中是否包含Query.Mass列
  if (!"Query.Mass" %in% colnames(sample_intensity_data)) {
    stop("样本强度数据中未找到Query.Mass列")
  }
  
  # 简化合并：直接将样本强度数据与最佳匹配化合物合并
  # 不需要复杂的合并，因为样本强度数据已经包含了我们需要的主要信息
  
  # 筛选最佳匹配的化合物
  final_data <- sample_intensity_data %>%
    filter(Matched.Compound %in% best_matches$Matched.Compound)
  
  # 合并化合物名称信息
  final_data <- merge(
    final_data,
    compound_info[, c("Matched.Compound", "name", "formula", "monoiso_molecular_weight")],
    by = "Matched.Compound",
    all.x = TRUE
  )
  
  # 调试信息
  message("筛选后数据维度: ", nrow(final_data), " 行, ", ncol(final_data), " 列")
  message("final_data列名: ", paste(colnames(final_data), collapse = ", "))
  
  # 检查Query.Mass列是否存在
  if (!"Query.Mass" %in% colnames(final_data)) {
    stop("final_data中不存在Query.Mass列，可用列名: ", paste(colnames(final_data), collapse = ", "))
  }
  
  # 安全地转换Query.Mass
  final_data$Query.Mass <- as.numeric(as.character(final_data$Query.Mass))
  
  if (any(is.na(final_data$Query.Mass))) {
    na_count <- sum(is.na(final_data$Query.Mass))
    warning("Query.Mass 转换产生 ", na_count, " 个NA值，使用0替换")
    final_data$Query.Mass[is.na(final_data$Query.Mass)] <- 0
  }
  
  # 创建表达矩阵 - 使用样本强度列
  expr_matrix <- as.matrix(final_data[, sample_intensity_cols])
  
  # 设置行名
  rownames(expr_matrix) <- paste(
    ifelse(is.na(final_data$name), "Unknown", final_data$name), 
    round(final_data$Query.Mass, 4), 
    sep = "_"
  )
  
  # 移除可能的NA行名
  valid_rows <- !is.na(rownames(expr_matrix)) & rownames(expr_matrix) != "NA_NA" & 
                !is.na(rownames(expr_matrix)) & rownames(expr_matrix) != "Unknown_NA"
  expr_matrix <- expr_matrix[valid_rows, , drop = FALSE]
  
  message("表达矩阵维度: ", nrow(expr_matrix), " 行, ", ncol(expr_matrix), " 列")
  
  # 准备样本分组信息
  design_clean <- design_data %>%
    filter(!is.na(SampleID)) %>%
    mutate(
      Group_Batch = paste(group, Batch, sep = "_"),
      Sample_Type = factor(Sample_Type, levels = c("Study"))
    )
  
  # 确保样本顺序一致
  matched_samples <- intersect(sample_intensity_cols, design_clean$SampleID)
  
  # 报告缺失样本
  missing_in_design <- setdiff(sample_intensity_cols, design_clean$SampleID)
  missing_in_matrix <- setdiff(design_clean$SampleID, sample_intensity_cols)
  
  if (length(missing_in_design) > 0) {
    message("警告: 以下样本在实验设计表中缺失: ", paste(missing_in_design, collapse = ", "))
  }
  
  if (length(missing_in_matrix) > 0) {
    message("警告: 以下样本在表达矩阵中缺失: ", paste(missing_in_matrix, collapse = ", "))
  }
  
  # 只保留匹配的样本
  if (length(matched_samples) > 0) {
    expr_matrix <- expr_matrix[, matched_samples, drop = FALSE]
    design_matched <- design_clean %>% filter(SampleID %in% matched_samples)
    
    # 重新排列设计表以匹配表达矩阵的列顺序
    design_ordered <- design_matched[match(colnames(expr_matrix), design_matched$SampleID), ]
  } else {
    stop("没有匹配的样本")
  }
  
  # 返回整理好的数据
  return(list(
    expr_matrix = expr_matrix,
    sample_info = design_ordered,
    compound_info = final_data[valid_rows, ],
    sample_cols = sample_intensity_cols,
    matched_samples = matched_samples,
    all_samples_present = length(matched_samples) == length(sample_intensity_cols)
  ))
}

# ====================================================
# PCA分析及可视化主函数（修复版）
# ====================================================
perform_pca_analysis <- function(data_list, output_dir, 
                                 group_var = "group",  # 默认使用group分组
                                 shape_var = NULL,     # 可选形状变量
                                 img_name = "pca_pair_plot", 
                                 pc_num = 3, dpi = 300, width = 10) {
  
  # 提取表达矩阵和样本信息
  expr_matrix <- data_list$expr_matrix
  sample_info <- data_list$sample_info
  
  # 检查分组变量是否存在
  if (!group_var %in% colnames(sample_info)) {
    stop("分组变量 '", group_var, "' 不在实验设计表中。可用变量: ", 
         paste(colnames(sample_info), collapse = ", "))
  }
  
  # 数据验证和清理
  # 1. 检查无限值
  if (any(is.infinite(expr_matrix))) {
    message("发现无限值，替换为NA")
    expr_matrix[is.infinite(expr_matrix)] <- NA
  }
  
  # 2. 检查负值（不应该存在）
  if (any(expr_matrix < 0, na.rm = TRUE)) {
    message("发现负值，替换为0")
    expr_matrix[expr_matrix < 0] <- 0
  }
  
  # 3. 检查零值（对数转换问题）
  if (any(expr_matrix == 0, na.rm = TRUE)) {
    message("发现零值，添加伪计数")
    min_nonzero <- min(expr_matrix[expr_matrix > 0], na.rm = TRUE)
    expr_matrix[expr_matrix == 0] <- 0.5 * min_nonzero
  }
  
  # 4. 处理缺失值
  if (any(is.na(expr_matrix))) {
    na_count <- sum(is.na(expr_matrix))
    na_percent <- round(100 * na_count / length(expr_matrix), 2)
    message("发现 ", na_count, " 个缺失值 (", na_percent, "%)")
    
    # 简单填充：使用列中位数填充
    for (j in 1:ncol(expr_matrix)) {
      col_median <- median(expr_matrix[, j], na.rm = TRUE)
      expr_matrix[is.na(expr_matrix[, j]), j] <- col_median
    }
  }
  
  # 数据预处理 - 对数转换和标准化
  expr_matrix <- log10(expr_matrix + 1)  # 对数转换避免极端值
  expr_matrix <- scale(expr_matrix)     # 标准化
  
  # 再次检查清理后的数据
  if (any(is.na(expr_matrix) | is.infinite(expr_matrix) | is.nan(expr_matrix))) {
    stop("数据清理后仍存在无效值")
  }
  
  # 执行PCA
  pca_result <- prcomp(t(expr_matrix), center = TRUE, scale. = TRUE)
  
  # 计算方差解释率 (修复关键错误)
  variance_prop <- pca_result$sdev^2 / sum(pca_result$sdev^2)
  
  # 准备元数据类型
  meta_types <- list()
  for (col in colnames(sample_info)) {
    if (is.numeric(sample_info[[col]])) {
      meta_types[[col]] <- "cont"
    } else {
      meta_types[[col]] <- "disc"
    }
  }
  
  # 创建结果对象
  result_obj <- list(
    dataSet = list(
      cls = factor(sample_info[[group_var]]),
      meta.info = sample_info,
      meta.types = meta_types,
      type = "massspec"
    ),
    analSet = list(
      pca = list(
        x = pca_result$x,
        variance = variance_prop * 100  # 转换为百分比
      )
    )
  )
  
  # 创建输出目录
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # 生成完整图像路径
  img_path <- file.path(output_dir, paste0(img_name, ".png"))
  
  # 调用可视化函数
  .plot.pca.pair.meta(
    mSetObj = result_obj,
    imgName = img_path,
    pc_num = pc_num,
    dpi = dpi,
    width = width,
    meta = group_var,
    metaShape = shape_var
  )
  
  # 返回PCA结果
  return(list(
    pca_result = pca_result,
    variance_prop = variance_prop,
    sample_info = sample_info,
    output_path = img_path,
    all_samples_matched = data_list$all_samples_present
  ))
}

# ====================================================
# PCA可视化函数（修复版）
# ====================================================
.plot.pca.pair.meta <- function(mSetObj = NA,
                                imgName,
                                format = snakemake@params$format,
                                dpi = snakemake@params$dpi,
                                width = snakemake@params$width,
                                pc_num = snakemake@params$pc_num,
                                meta = snakemake@params$meta,
                                metaShape = snakemake@params$metaShape) {
  
  # 设置默认宽度
  w <- ifelse(is.na(width) || width == 0, 10, width)
  h <- w 
  
  # 创建绘图设备
  Cairo::Cairo(file = imgName, unit = "in", dpi = dpi,
               width = w, height = h, type = format, bg = "white")
  
  # 提取PCA结果
  data <- as.data.frame(mSetObj$analSet$pca$x[, 1:pc_num])
  
  # 正确计算方差贡献率百分比
  total_variance <- sum(mSetObj$analSet$pca$variance)
  variance_percent <- mSetObj$analSet$pca$variance[1:pc_num] / total_variance * 100
  
  pclabels <- paste0("PC", 1:pc_num, " (",
                     round(variance_percent, 1),
                     "%)")
  
  # 处理元数据
  meta.info <- mSetObj$dataSet$meta.info
  inx <- which(colnames(meta.info) == meta)
  
  if (length(inx) == 0) {
    stop("元数据变量 '", meta, "' 未找到")
  }
  
  cls <- meta.info[[inx]]
  cls.type <- mSetObj$dataSet$meta.types[[inx]]
  
  # 处理形状变量
  shape.ok <- !is.null(metaShape) && metaShape %in% colnames(meta.info)
  if (shape.ok) {
    cls2 <- meta.info[[metaShape]]
    cls.type2 <- mSetObj$dataSet$meta.types[[metaShape]]
  } else {
    cls2 <- NULL
    cls.type2 <- "none"
  }
  
  # 计算PERMANOVA p值
  pc.mat <- as.matrix(data)
  pval.mat <- matrix(NA_real_, pc_num, pc_num)
  
  if (length(unique(cls)) > 1) {
    for (i in 1:(pc_num - 1)) {
      for (j in (i + 1):pc_num) {
        # 使用所有主成分计算距离矩阵
        dist_matrix <- dist(pc.mat[, c(i, j)])
        # 执行PERMANOVA
        permanova <- adonis2(dist_matrix ~ cls, permutations = 999)
        pval.mat[i, j] <- permanova$`Pr(>F)`[1]
      }
    }
  }
  
  # 创建带有p值的上三角面板函数
  upper_density_with_p <- function(p.mat) {
    function(data, mapping, ...) {
      var_x <- sub("^~", "", deparse(mapping$x))
      var_y <- sub("^~", "", deparse(mapping$y))
      i <- match(var_y, colnames(data))
      j <- match(var_x, colnames(data))
      
      ptxt <- if (!is.na(p.mat[i, j])) {
        if (p.mat[i, j] < 0.001) "p < 0.001" else sprintf("p = %.3f", p.mat[i, j])
      } else ""
      
      xmid <- mean(range(data[[var_x]], na.rm = TRUE))
      ymid <- mean(range(data[[var_y]], na.rm = TRUE))
      
      GGally::ggally_density(data, mapping, alpha = 0.45, colour = NA) +
        annotate("text", x = xmid, y = ymid, label = ptxt,
                 size = 4.5, fontface = "bold") +
        theme_bw()
    }
  }
  
  # 绘图逻辑
  if (cls.type == "disc") {
    if (!is.factor(cls)) cls <- factor(cls)
    
    # 创建颜色方案
    uniq.cols <- scales::hue_pal()(length(unique(cls)))
    names(uniq.cols) <- levels(cls)
    
    if (shape.ok && cls.type2 == "disc") {
      # 颜色 + 形状
      if (!is.factor(cls2)) cls2 <- factor(cls2)
      uniq.pchs <- 1:length(levels(cls2))
      
      p <- ggpairs(
        data,
        mapping = aes(colour = cls, shape = cls2),
        columns = 1:pc_num,
        lower = list(continuous = wrap("points", size = 1.5)),
        upper = list(continuous = upper_density_with_p(pval.mat)),
        diag = list(continuous = wrap("densityDiag", alpha = 0.5)),
        columnLabels = pclabels
      ) +
        scale_colour_manual(values = uniq.cols, name = meta) +
        scale_shape_manual(values = uniq.pchs, name = metaShape) +
        theme_bw()
      
    } else {
      # 仅颜色
      p <- ggpairs(
        data,
        mapping = aes(colour = cls),
        columns = 1:pc_num,
        lower = list(continuous = wrap("points", size = 1.5)),
        upper = list(continuous = upper_density_with_p(pval.mat)),
        diag = list(continuous = wrap("densityDiag", alpha = 0.5)),
        columnLabels = pclabels
      ) +
        scale_colour_manual(values = uniq.cols, name = meta) +
        theme_bw()
    }
    
    print(p)
    
  } else {
    # 连续型变量的处理（如果需要）
    message("连续型分组变量的可视化暂未实现，使用默认分组")
  }
  
  # 关闭设备
  dev.off()
  
  message("PCA plot saved to: ", imgName)
}

# ====================================================
# 生成多种分组的PCA分析
# ====================================================
generate_all_pca_analyses <- function(data_list, output_dir) {
  analyses <- list()
  
  # 定义不同的分组方案
  grouping_schemes <- list(
    list(name = "by_group", group_var = "group", shape_var = NULL),
    list(name = "by_sample_type", group_var = "Sample_Type", shape_var = NULL)
  )
  
  for (scheme in grouping_schemes) {
    cat("正在生成PCA分析:", scheme$name, "\n")
    
    tryCatch({
      result <- perform_pca_analysis(
        data_list = data_list,
        output_dir = output_dir,
        group_var = scheme$group_var,
        shape_var = scheme$shape_var,
        img_name = paste0("pca_", scheme$name),
        pc_num = 3,
        dpi = 300,
        width = 12
      )
      analyses[[scheme$name]] <- result
    }, error = function(e) {
      cat("分析失败:", scheme$name, "-", e$message, "\n")
    })
  }
  
  return(analyses)
}

# ====================================================
# 主执行流程
# ====================================================

# 设置文件路径
input_dir <- snakemake@input$scoring_result_file
intensity_path <- file.path(input_dir, "Metabolite_Scores_Complete.csv")
input_dir_2 <- snakemake@input$ms2fun_result_file_1
details_path <- file.path(input_dir_2, "matched_compounds_with_intensity.csv")
compound_info_path <- file.path(input_dir_2, "detailed_matched_compounds.csv")
design_path <- snakemake@input$design_file
output_dir <- snakemake@output$pca_result_dir

# 准备数据
cat("正在读取和整合数据...\n")
data_list <- prepare_pca_data(intensity_path, details_path, design_path, compound_info_path)

# 检查样本匹配情况
if (!data_list$all_samples_present) {
  cat("警告: 部分样本在实验设计表中未找到匹配\n")
}

cat("样本信息摘要:\n")
print(table(data_list$sample_info$group, data_list$sample_info$Timepoint))

# 执行多种PCA分析
cat("开始执行PCA分析...\n")
all_results <- generate_all_pca_analyses(data_list, output_dir)

# 输出结果摘要
cat("\nPCA分析完成！\n")
for (analysis_name in names(all_results)) {
  result <- all_results[[analysis_name]]
  cat("\n分析:", analysis_name, "\n")
  cat("主成分方差解释率: PC1 =", round(result$variance_prop[1] * 100, 1), 
      "%, PC2 =", round(result$variance_prop[2] * 100, 1), 
      "%, PC3 =", round(result$variance_prop[3] * 100, 1), "%\n")
  cat("输出文件:", result$output_path, "\n")
}

# 生成样本信息摘要
sample_summary <- data_list$sample_info %>%
  group_by(group, Timepoint, Sample_Type) %>%
  summarise(n = n(), .groups = 'drop')

cat("\n样本分组摘要:\n")
print(sample_summary)
# ==================== 创建完成标记 ====================
cat("创建完成标记文件...\n")

# 使用 Snakemake 的输出路径
base_dir <- snakemake@output$pca_result_dir
complete_file <- snakemake@output$complete_file_10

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
