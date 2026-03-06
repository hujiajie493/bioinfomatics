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

# 定义需要的包列表（添加可视化包）
required_packages <- c("qs", "imputeLCMD", "pcaMethods", "impute", "readxl", "tmvtnorm", "magrittr", "data.table",
                      "ggplot2", "reshape2", "corrplot", "ggfortify")

# 安装和加载所有必需的包
cat("正在检查并安装必要的R包...\n")
install_and_load_packages(required_packages)
cat("所有包加载完成！\n")

# ======================== 自定义QRILC函数 ========================
impute.QRILC.moderate <- function(dataSet.mvs, tune.sigma = 1) {
  nFeatures <- dim(dataSet.mvs)[1]
  nSamples <- dim(dataSet.mvs)[2]
  dataSet.imputed <- dataSet.mvs
  QR.obj <- list()
  
  for (i in 1:nSamples) {
    curr.sample <- dataSet.mvs[, i]
    
    # 计算缺失比例（0值视为缺失）
    pNAs <- length(which(curr.sample == 0 | is.na(curr.sample))) / length(curr.sample)
    
    # 处理全缺失列
    if (all(curr.sample == 0 | is.na(curr.sample))) {
      dataSet.imputed[, i] <- 0
      QR.obj[[i]] <- NULL
      next
    }
    
    # 只考虑非零非缺失值
    non_zero_vals <- curr.sample[curr.sample > 0 & !is.na(curr.sample)]
    if (length(non_zero_vals) == 0) {
      min.val <- 1e-6
    } else {
      min.val <- min(non_zero_vals, na.rm = TRUE)
    }
    
    # 创建用于分位数回归的数据
    upper.q <- 0.99
    q.normal <- qnorm(seq((pNAs + 0.001), (upper.q + 0.001),
                          (upper.q - pNAs) / (upper.q * 100)), mean = 0, sd = 1)
    
    # 使用非零值计算分位数
    q.curr.sample <- quantile(curr.sample[curr.sample > 0 & !is.na(curr.sample)], 
                              probs = seq(0.001, (upper.q + 0.001), 0.01), na.rm = TRUE)
    
    # 分位数回归建模
    temp.QR <- lm(q.curr.sample ~ q.normal)
    QR.obj[[i]] <- temp.QR
    mean.CDD <- temp.QR$coefficients[1]
    sd.CDD <- as.numeric(temp.QR$coefficients[2])
    
    # 生成填充值
    data.to.imp <- tryCatch(
      tmvtnorm::rtmvnorm(
        n = nFeatures,
        mean = mean.CDD,
        sigma = sd.CDD * tune.sigma,
        upper = qnorm((pNAs + 0.001), mean = mean.CDD, sd = sd.CDD),
        algorithm = "gibbs"
      ),
      error = function(e) {
        if (sum(curr.sample > 0 & !is.na(curr.sample)) == 1) {
          return(rep(curr.sample[curr.sample > 0 & !is.na(curr.sample)][1], nFeatures))
        } else if (sum(curr.sample > 0 & !is.na(curr.sample)) == 0) {
          return(rep(0, nFeatures))
        } else {
          # 使用几何均值作为后备
          log_vals <- log(curr.sample[curr.sample > 0 & !is.na(curr.sample)])
          geo_mean <- exp(mean(log_vals))
          return(rep(geo_mean, nFeatures))
        }
      }
    )
    
    # 应用填充值
    curr.sample.imputed <- curr.sample
    missing_idx <- which(curr.sample == 0 | is.na(curr.sample))
    curr.sample.imputed[missing_idx] <- data.to.imp[missing_idx]
    
    # 确保没有负值
    curr.sample.imputed[curr.sample.imputed < 0] <- min.val
    
    dataSet.imputed[, i] <- curr.sample.imputed
  }
  
  results <- list(dataSet.imputed, QR.obj)
  return(results)
}

# ======================== 可视化函数 ========================

# 1. 缺失值热图
plot_missingness_heatmap <- function(before_data, after_data, output_path) {
  # 计算缺失值矩阵
  missing_before <- is.na(before_data)
  missing_after <- is.na(after_data)
  
  # 如果数据太大，随机抽样部分特征显示
  max_features <- 100
  if (ncol(missing_before) > max_features) {
    set.seed(123)
    sampled_features <- sample(1:ncol(missing_before), max_features)
    missing_before <- missing_before[, sampled_features]
    missing_after <- missing_after[, sampled_features]
    cat("数据过大，随机抽取", max_features, "个特征进行可视化\n")
  }
  
  # 转换为长格式
  melt_before <- reshape2::melt(missing_before)
  melt_after <- reshape2::melt(missing_after)
  
  colnames(melt_before) <- c("Sample", "Feature", "Missing")
  colnames(melt_after) <- c("Sample", "Feature", "Missing")
  
  melt_before$Stage <- "填补前"
  melt_after$Stage <- "填补后"
  
  combined_data <- rbind(melt_before, melt_after)
  
  # 绘制热图
  p <- ggplot2::ggplot(combined_data, ggplot2::aes(x = Feature, y = Sample, fill = Missing)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_manual(values = c("FALSE" = "blue", "TRUE" = "red")) +
    ggplot2::facet_wrap(~Stage, scales = "free_x", ncol = 1) +
    ggplot2::labs(title = "缺失值分布热图", x = "特征", y = "样本") +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(size = 6))
  
  ggplot2::ggsave(file.path(output_path, "01_missingness_heatmap.png"), p, 
                 width = 10, height = 8, dpi = 300)
  cat("生成缺失值热图: 01_missingness_heatmap.png\n")
  return(p)
}

# 2. 数据分布密度图
plot_distribution_comparison <- function(before_data, after_data, output_path) {
  # 对数转换（代谢组学数据通常需要）
  log_before <- log10(before_data + 1)  # +1避免log(0)
  log_after <- log10(after_data + 1)
  
  # 转换为长格式
  melt_before <- reshape2::melt(log_before)
  melt_after <- reshape2::melt(log_after)
  
  melt_before$Stage <- "填补前"
  melt_after$Stage <- "填补后"
  
  combined_data <- rbind(melt_before, melt_after)
  
  # 绘制密度图
  p <- ggplot2::ggplot(combined_data, ggplot2::aes(x = value, fill = Stage)) +
    ggplot2::geom_density(alpha = 0.5) +
    ggplot2::labs(title = "填补前后数据分布对比", 
                  x = "Log10(强度值 + 1)", y = "密度") +
    ggplot2::theme_minimal() +
    ggplot2::scale_fill_manual(values = c("填补前" = "red", "填补后" = "blue"))
  
  ggplot2::ggsave(file.path(output_path, "02_distribution_comparison.png"), p, 
                 width = 10, height = 6, dpi = 300)
  cat("生成分布对比图: 02_distribution_comparison.png\n")
  return(p)
}

# 3. 样本相关性热图
plot_correlation_heatmap <- function(before_data, after_data, output_path) {
  # 计算样本间相关性矩阵
  cor_before <- cor(t(before_data), use = "pairwise.complete.obs")
  cor_after <- cor(t(after_data), use = "complete.obs")
  
  # 保存相关性热图
  png(file.path(output_path, "03_correlation_comparison.png"), 
      width = 12, height = 6, units = "in", res = 300)
  par(mfrow = c(1, 2))
  
  # 填补前相关性热图
  corrplot::corrplot(cor_before, method = "color", type = "upper", 
                     title = "填补前样本相关性", mar = c(0, 0, 1, 0))
  
  # 填补后相关性热图
  corrplot::corrplot(cor_after, method = "color", type = "upper", 
                     title = "填补后样本相关性", mar = c(0, 0, 1, 0))
  
  dev.off()
  cat("生成相关性热图: 03_correlation_comparison.png\n")
}

# 4. PCA分析图
plot_pca_comparison <- function(before_data, after_data, sample_info, output_path) {
  # 执行PCA（处理缺失值）
  perform_pca <- function(data) {
    # 处理缺失值：用列均值填充
    data_imputed <- apply(data, 2, function(x) {
      x[is.na(x)] <- mean(x, na.rm = TRUE)
      return(x)
    })
    
    pca_result <- prcomp(data_imputed, scale. = TRUE)
    return(pca_result)
  }
  
  # PCA分析
  pca_before <- perform_pca(before_data)
  pca_after <- perform_pca(after_data)
  
  # 创建PCA结果数据框
  pca_df_before <- data.frame(
    PC1 = pca_before$x[, 1],
    PC2 = pca_before$x[, 2],
    Stage = "填补前",
    Group = sample_info$Group
  )
  
  pca_df_after <- data.frame(
    PC1 = pca_after$x[, 1],
    PC2 = pca_after$x[, 2],
    Stage = "填补后",
    Group = sample_info$Group
  )
  
  pca_combined <- rbind(pca_df_before, pca_df_after)
  
  # 绘制PCA图
  p <- ggplot2::ggplot(pca_combined, ggplot2::aes(x = PC1, y = PC2, color = Group, shape = Stage)) +
    ggplot2::geom_point(size = 3, alpha = 0.7) +
    ggplot2::labs(title = "填补前后PCA分析", 
                  x = paste0("PC1 (", round(summary(pca_before)$importance[2,1]*100, 1), "%)"),
                  y = paste0("PC2 (", round(summary(pca_before)$importance[2,2]*100, 1), "%)")) +
    ggplot2::theme_minimal() +
    ggplot2::scale_color_brewer(palette = "Set1")
  
  ggplot2::ggsave(file.path(output_path, "04_pca_comparison.png"), p, 
                 width = 10, height = 8, dpi = 300)
  cat("生成PCA分析图: 04_pca_comparison.png\n")
  return(p)
}

# ======================== 主填补函数 ========================
my.impute.missing <- function(mSetObj = NA,
                              method = "auto",
                              input_dir = snakemake@input$imputation_file,
                              imputation_file = file.path(input_dir, "feature_intensity_table.csv"),
                              output_path = snakemake@output$imputation_result_file,
                              design_path = snakemake@input$design_file) {
  
  # 创建输出目录
  if (!dir.exists(output_path)) {
    dir.create(output_path, recursive = TRUE, showWarnings = FALSE)
    cat("创建输出目录:", output_path, "\n")
  }
  
  # 创建可视化子目录
  viz_path <- file.path(output_path, "visualization")
  if (!dir.exists(viz_path)) {
    dir.create(viz_path, recursive = TRUE, showWarnings = FALSE)
    cat("创建可视化目录:", viz_path, "\n")
  }
  
  # 读取输入数据
  if (file.exists(imputation_file)) {
    raw_data <- read.csv(imputation_file, check.names = FALSE)
    cat("原始数据维度:", dim(raw_data), "\n")
    
    # 提取样本数据（从第4列到最后一列）
    sample_data <- raw_data[, 4:ncol(raw_data)]
    
    # 清洗样本名：去除.mzML后缀
    colnames(sample_data) <- gsub("\\.mzML$", "", colnames(sample_data))
    cat("样本名已清洗，去除.mzML后缀\n")
    
    # 创建特征标识作为行名
    feature_ids <- paste(raw_data[[1]], raw_data[[2]], raw_data[[3]], sep = "_")
    rownames(sample_data) <- feature_ids
    
    # 转置矩阵，使样本为行，特征为列
    int.mat <- t(sample_data)
    
    cat("处理后的数据维度:", dim(int.mat), "\n")
    cat("样本数量:", nrow(int.mat), "\n")
    cat("特征数量:", ncol(int.mat), "\n")
    cat("样本名示例:", head(rownames(int.mat)), "\n")
    
    # 将0值转换为NA（因为0表示缺失值）
    int.mat[int.mat == 0] <- NA
    na_count_before <- sum(is.na(int.mat))
    cat("检测到", na_count_before, "个缺失值（0值）\n")
    
    # 保存填补前的数据用于可视化
    before_imputation <- int.mat
    
  } else {
    stop("输入文件不存在: ", imputation_file)
  }
  
  # 读取实验设计表
  if (file.exists(design_path)) {
    design_df <- readxl::read_excel(design_path)
    cat("成功读取实验设计表\n")
    cat("实验设计表维度:", dim(design_df), "\n")
    
    # 检查分组列是否存在
    if (!"group" %in% colnames(design_df)) {
      stop("实验设计表中找不到名为'group'的分组列")
    }
    
    # 自动检测样本ID列名
    sample_id_col <- NULL
    possible_id_cols <- c("SampleID", "sample_id", "Sample", "sample", "ID")
    for (col in possible_id_cols) {
      if (col %in% colnames(design_df)) {
        sample_id_col <- col
        break
      }
    }
    
    if (is.null(sample_id_col)) {
      stop("找不到样本ID列")
    }
    
    cat("使用样本ID列:", sample_id_col, "\n")
    
    # 获取数据中的样本ID
    data_samples <- rownames(int.mat)
    
    # 确保设计表中的样本ID是字符型
    design_df[[sample_id_col]] <- as.character(design_df[[sample_id_col]])
    
    # 找出数据样本和设计表样本的交集
    common_samples <- intersect(data_samples, design_df[[sample_id_col]])
    cat("匹配的样本数量:", length(common_samples), "\n")
    
    if (length(common_samples) == 0) {
      cat("数据中的样本:", head(data_samples), "\n")
      cat("设计表中的样本:", head(design_df[[sample_id_col]]), "\n")
      stop("没有找到匹配的样本ID")
    }
    
    # 只保留匹配的样本
    int.mat <- int.mat[common_samples, , drop = FALSE]
    data_samples <- common_samples
    
    # 筛选设计表，只保留匹配的样本
    matched_design <- design_df[design_df[[sample_id_col]] %in% common_samples, ]
    
    # 按数据样本顺序排序设计表
    matched_design <- matched_design[match(data_samples, matched_design[[sample_id_col]]), ]
    
    # 将N/A和NA值替换为"Unknown"
    cat("原始分组统计:\n")
    print(table(matched_design$group))
    
    na_indices <- matched_design$group == "N/A" | is.na(matched_design$group)
    if (sum(na_indices) > 0) {
      cat("发现", sum(na_indices), "个样本的分组为N/A/NA，将替换为'Unknown'分组\n")
      matched_design$group[na_indices] <- "Unknown"
    }
    
    # 创建分组信息数据框
    meta.info <- data.frame(Group = matched_design$group)
    rownames(meta.info) <- data_samples
    
    cat("处理后的分组统计:\n")
    print(table(meta.info$Group))
    
  } else {
    stop("实验设计表不存在: ", design_path)
  }
  
  # 检查数据是否为空
  if (nrow(int.mat) == 0) {
    stop("没有有效的样本数据可供分析")
  }
  
  # 初始化mSetObj
  if (is.na(mSetObj)) {
    mSetObj <- list(
      dataSet = list(
        meta.info = meta.info,
        cls = factor(meta.info$Group)
      ),
      msgSet = list(replace.msg = "")
    )
    cat("使用实验设计表的分组信息初始化mSetObj\n")
  }
  
  # 获取分组信息
  grp <- as.character(mSetObj$dataSet$cls)
  
  cat("分组向量长度:", length(grp), "数据行数:", nrow(int.mat), "\n")
  
  if (length(grp) != nrow(int.mat)) {
    stop("分组向量长度与数据不匹配！")
  }
  
  uniq.grp <- unique(grp)
  cat("检测到", length(uniq.grp), "个有效分组:", paste(uniq.grp, collapse=", "), "\n")
  
  # 三层容错填补机制
  cat("开始执行三层容错填补策略...\n")
  cat("策略: 自定义QRILC → 改进KNN → 最小值十分之一\n\n")
  
  new.mat <- NULL
  used_method <- "未知"
  error_messages <- c()
  
  # 第一层：尝试自定义QRILC填补
  cat("=== 第一层：尝试自定义QRILC填补 ===\n")
  tryCatch({
    set.seed(12345)
    
    # 处理全为0或NA的情况
    non_zero_vals <- int.mat[int.mat > 0 & !is.na(int.mat)]
    if (length(non_zero_vals) == 0) {
      min.pos <- 1e-6
    } else {
      min.pos <- min(non_zero_vals, na.rm = TRUE)
    }
    offset <- 0.5 * min.pos
    
    # 对数转换
    log.mat <- log(int.mat + offset, base = 2)
    
    # 使用自定义的QRILC实现
    qr.res <- impute.QRILC.moderate(t(log.mat))
    imp.mat <- qr.res[[1]]
    
    if (is.data.frame(imp.mat)) {
      imp.mat <- as.matrix(imp.mat)
    }
    
    # 反向转换
    log.imp <- t(imp.mat)
    new.mat <- (2 ^ log.imp) - offset
    
    # 确保没有负值
    new.mat[new.mat < 0] <- min.pos / 10
    
    rownames(new.mat) <- rownames(int.mat)
    colnames(new.mat) <- colnames(int.mat)
    
    used_method <- "自定义QRILC"
    cat("✓ 自定义QRILC填补成功完成！\n")
    
  }, error = function(e) {
    error_messages <<- c(error_messages, paste("自定义QRILC失败:", e$message))
    cat("✗ 自定义QRILC填补失败，将尝试改进KNN填补...\n")
  })
  
  # 第二层：如果QRILC失败，尝试改进的KNN填补
  if (is.null(new.mat)) {
    cat("\n=== 第二层：尝试改进KNN填补 ===\n")
    tryCatch({
      # 使用改进的KNN填补方法
      new.mat <- int.mat
      
      # 按分组处理
      for (g in levels(grp)) {
        cat("处理分组:", g, "\n")
        group_indices <- which(grp == g)
        sub_e <- int.mat[group_indices, , drop = FALSE]
        
        # 处理缺失值过多的特征
        bad_data_index <- which(apply(sub_e, 2, function(x) sum(is.na(x))/nrow(sub_e) > 0.8))
        if (length(bad_data_index) > 0) {
          cat("发现", length(bad_data_index), "个缺失率>80%的特征\n")
          for (i in bad_data_index) {
            non_missing_vals <- sub_e[, i][!is.na(sub_e[, i])]
            if (length(non_missing_vals) > 0) {
              min_val <- min(non_missing_vals)
              sub_e[is.na(sub_e[, i]), i] <- 0.5 * min_val
            } else {
              sub_e[is.na(sub_e[, i]), i] <- 1e-6
            }
          }
        }
        
        # 应用KNN填补
        if (ncol(sub_e) > 1) {  # 确保有多个特征
          sub_e_imputed <- t(impute::impute.knn(t(sub_e))$data)
        } else {
          sub_e_imputed <- sub_e  # 单列数据不进行KNN
        }
        
        # 更新结果矩阵
        new.mat[group_indices, ] <- sub_e_imputed
      }
      
      used_method <- "改进KNN"
      cat("✓ 改进KNN填补成功完成！\n")
      
    }, error = function(e) {
      error_messages <<- c(error_messages, paste("改进KNN失败:", e$message))
      cat("✗ 改进KNN填补失败，将使用最小值十分之一填补...\n")
    })
  }
  
  # 第三层：如果KNN也失败，使用最小值十分之一填补
  if (is.null(new.mat)) {
    cat("\n=== 第三层：使用最小值十分之一填补 ===\n")
    tryCatch({
      # 最小值十分之一填补函数
      ReplaceMissingByLoD <- function(mat) {
        apply(mat, 2, function(x) {
          pos_vals <- x[x > 0 & !is.na(x)]
          if (length(pos_vals) > 0) {
            lod <- min(pos_vals) / 10  # 使用十分之一
          } else {
            lod <- 1e-6
          }
          x[is.na(x)] <- lod
          return(x)
        })
      }
      
      new.mat <- ReplaceMissingByLoD(int.mat)
      used_method <- "最小值十分之一"
      cat("✓ 最小值十分之一填补成功完成！\n")
      
    }, error = function(e) {
      error_messages <<- c(error_messages, paste("最小值十分之一失败:", e$message))
      cat("✗ 所有填补方法均失败！\n")
      stop("所有填补方法均失败，请检查数据质量")
    })
  }
  
  # 验证填补结果
  if (!is.null(new.mat)) {
    na_count_after <- sum(is.na(new.mat))
    na_count_before <- na_count_before
    
    cat("\n填补结果验证:\n")
    cat("填补前缺失值数量:", na_count_before, "\n")
    cat("填补后缺失值数量:", na_count_after, "\n")
    cat("填补率:", round((1 - na_count_after/na_count_before) * 100, 2), "%\n")
    
    if (na_count_after > 0) {
      cat("警告: 填补后仍有", na_count_after, "个缺失值\n")
    }
    
    # 检查负值
    negative_count <- sum(new.mat < 0, na.rm = TRUE)
    if (negative_count > 0) {
      cat("警告: 填补后存在", negative_count, "个负值，已替换为最小值的1/10\n")
      min_val <- min(new.mat[new.mat > 0], na.rm = TRUE)
      new.mat[new.mat < 0] <- min_val / 10
    }
  }
  
  # 保存结果
  output_file <- file.path(output_path, paste0("imputed_data_", used_method, ".csv"))
  write.csv(new.mat, output_file)
  
  # ======================== 生成可视化图表 ========================
  cat("\n开始生成填补效果可视化图表...\n")
  
  # 确保数据维度一致
  common_samples <- intersect(rownames(before_imputation), rownames(new.mat))
  before_viz <- before_imputation[common_samples, ]
  after_viz <- new.mat[common_samples, ]
  sample_info_viz <- meta.info[common_samples, , drop = FALSE]
  
  cat("用于可视化的样本数量:", length(common_samples), "\n")
  
  # 1. 缺失值热图
  cat("生成缺失值热图...\n")
  plot_missingness_heatmap(before_viz, after_viz, viz_path)
  
  # 2. 数据分布密度图
  cat("生成数据分布对比图...\n")
  plot_distribution_comparison(before_viz, after_viz, viz_path)
  
  # 3. 样本相关性热图
  cat("生成相关性热图...\n")
  plot_correlation_heatmap(before_viz, after_viz, viz_path)
  
  # 4. PCA分析图
  cat("生成PCA分析图...\n")
  plot_pca_comparison(before_viz, after_viz, sample_info_viz, viz_path)
  
  cat("所有可视化图表已保存至:", viz_path, "\n")
  
  # 生成详细的填补报告
  report_msg <- paste(
    "使用", used_method, "方法成功填补缺失值。",
    "填补策略: 自定义QRILC → 改进KNN → 最小值十分之一。",
    if (length(error_messages) > 0) {
      paste("错误记录:", paste(error_messages, collapse = "; "))
    } else {
      "所有方法均成功执行。"
    },
    "\n填补前缺失值数量:", na_count_before,
    "\n填补后缺失值数量:", na_count_after,
    "\n可视化图表已保存至:", viz_path
  )
  
  cat("\n填补完成！\n")
  cat("最终使用的方法:", used_method, "\n")
  cat("结果文件:", output_file, "\n")
  cat("错误记录:", if (length(error_messages) > 0) paste(error_messages, collapse = "; ") else "无", "\n")
  cat("填补报告:", report_msg, "\n")
  
  mSetObj$msgSet$replace.msg <- report_msg
  return(mSetObj)
}

# 主执行函数
main <- function() {
  cat("=== 代谢组学缺失值填补工具（三层容错策略） ===\n")
  
  # 设置参数
  input_dir = snakemake@input$imputation_file
  imputation_file = file.path(input_dir, "feature_intensity_table.csv")
  output_path = snakemake@output$imputation_result_file
  design_path = snakemake@input$design_file
  
  # 执行自动填补
  cat("开始执行三层容错填补策略...\n")
  result <- my.impute.missing(
    mSetObj = NA,
    method = "auto",
    imputation_file = imputation_file,
    output_path = output_path,
    design_path = design_path
  )
  
  cat("\n程序执行完成！\n")
}

# 运行主程序
cat("脚本开始执行...\n")
main()
cat("脚本执行结束！\n")
# ==================== 创建完成标记 ====================
cat("创建完成标记文件...\n")

# 使用 Snakemake 的输出路径
base_dir <- snakemake@output$imputation_result_file
complete_file <- snakemake@output$complete_file_5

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