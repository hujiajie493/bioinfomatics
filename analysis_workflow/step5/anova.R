# 基于评分结果的差异分析工具 - 优化版

# 主分析函数

perform_repeated_anova_analysis_scored <- function(){
    input_dir_1 = snakemake@input$scoring_file
    scored_file = file.path(input_dir_1, "Metabolite_Scores_Complete.csv")
    input_dir_2 = snakemake@input$ms2fun_result_file_2
    intensity_file = file.path(input_dir_2, "matched_compounds_with_intensity.csv")
    meta_file = snakemake@input$design_file
    output_dir = snakemake@output$anova_result_dir
    thresh = snakemake@params$thresh 
    p_cor = snakemake@params$p_cor 
    topN = snakemake@params$topN

  cat("=== 参数验证 ===\n")
  cat("input_dir_1:", input_dir_1, "\n")
  cat("scored_file:", scored_file, "\n")
  cat("input_dir_2:", input_dir_2, "\n")
  cat("intensity_file:", intensity_file, "\n")
  cat("meta_file:", meta_file, "\n")
  cat("output_dir:", output_dir, "\n")
  cat("thresh:", thresh, "\n")
  cat("p_cor:", p_cor, "\n")
  cat("topN:", topN, "\n")
  
  # 检查必需参数
  if (is.null(input_dir_1)) stop("input_dir_1 参数不能为NULL")
  if (is.null(scored_file)) stop("scored_file 参数不能为NULL")
  if (is.null(input_dir_2)) stop("input_dir_2 参数不能为NULL")
  if (is.null(intensity_file)) stop("intensity_file 参数不能为NULL")
  if (is.null(meta_file)) stop("meta_file 参数不能为NULL")
  if (is.null(output_dir)) stop("output_dir 参数不能为NULL") 
    
  # 加载必要的包
  if (!require(openxlsx)) {
    stop("请先安装openxlsx包: install.packages('openxlsx')")
  }
  if (!require(rstatix)) {
    stop("请先安装rstatix包: install.packages('rstatix')")
  }
  if (!require(ggplot2)) {
    stop("请先安装ggplot2包: install.packages('ggplot2')")
  }
  if (!require(ggrepel)) {
    stop("请先安装ggrepel包: install.packages('ggrepel')")
  }
  if (!require(dplyr)) {
    stop("请先安装dplyr包: install.packages('dplyr')")
  }
  
  # 创建输出目录
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    cat("创建输出目录:", output_dir, "\n")
  }
  
  # 设置工作目录到输出路径
  old_wd <- getwd()
  setwd(output_dir)
  cat("输出目录设置为:", output_dir, "\n")
  
  # 1. 读取数据
  cat("正在读取评分结果数据...\n")
  scored_data <- read.csv(scored_file, check.names = FALSE)
  intensity_data <- read.csv(intensity_file, check.names = FALSE)
  meta_data <- openxlsx::read.xlsx(meta_file)
  
  # 2. 筛选Rank为1的代谢物
  cat("筛选每个mz值中Rank为1的代谢物...\n")
  top_rank_data <- filter_top_rank_metabolites(scored_data, intensity_data)
  
  # 3. 处理数据映射
  processed_data <- resolve_scored_compounds_mapping(top_rank_data$scored, top_rank_data$intensity, meta_data)
  
  # 4. 执行ANOVA分析
  anova_results <- perform_anova_analysis_top_rank(processed_data, thresh, p_cor, topN)
  
  # 5. 生成结果和火山图
  generate_results_top_rank(anova_results, processed_data, thresh)
  
  # 恢复原始工作目录
  setwd(old_wd)
  
  cat("分析完成！结果保存在:", output_dir, "\n")
  return(anova_results)
}

# 筛选每个mz值中Rank为1的代谢物
filter_top_rank_metabolites <- function(scored_data, intensity_data) {
  cat("原始评分数据维度:", dim(scored_data), "\n")
  cat("原始强度数据维度:", dim(intensity_data), "\n")
  
  # 首先查看实际的列名
  cat("评分数据列名:\n")
  print(colnames(scored_data))
  cat("强度数据列名:\n")
  print(colnames(intensity_data))
  
  # 确保有Rank列
  if (!"Rank" %in% colnames(scored_data)) {
    # 尝试查找可能的Rank列变体
    rank_cols <- grep("rank|Rank", colnames(scored_data), value = TRUE, ignore.case = TRUE)
    if (length(rank_cols) > 0) {
      cat("找到可能的Rank列:", rank_cols, "\n")
      # 使用第一个匹配的列
      rank_col <- rank_cols[1]
    } else {
      stop("评分数据中缺少Rank列。现有列名:", paste(colnames(scored_data), collapse = ", "))
    }
  } else {
    rank_col <- "Rank"
  }
  
  # 筛选Rank为1的代谢物
  top_rank_scored <- scored_data[scored_data[[rank_col]] == 1, ]
  cat("筛选后Rank=1的代谢物数量:", nrow(top_rank_scored), "\n")
  
  if (nrow(top_rank_scored) == 0) {
    stop("错误: 没有找到Rank=1的代谢物")
  }
  
  # 安全地查看前几个代谢物信息
  cat("前5个Rank=1代谢物的信息:\n")
  # 只选择存在的列
  available_cols <- intersect(c("mz", "Matched_Compound", rank_col), colnames(top_rank_scored))
  if (length(available_cols) > 0) {
    print(head(top_rank_scored[, available_cols, drop = FALSE], 5))
  } else {
    cat("无法显示代谢物信息，列名不匹配\n")
  }
  
  # 提取对应的mz值和化合物名称
  if ("mz" %in% colnames(top_rank_scored) && "Matched_Compound" %in% colnames(top_rank_scored)) {
    top_mz_compounds <- unique(paste(top_rank_scored$mz, top_rank_scored$Matched_Compound, sep = "_"))
    cat("唯一mz-化合物组合数量:", length(top_mz_compounds), "\n")
    cat("前5个组合:", head(top_mz_compounds, 5), "\n")
  } else {
    # 如果列名不匹配，尝试查找类似的列
    mz_col <- grep("mz|mass", colnames(top_rank_scored), value = TRUE, ignore.case = TRUE)[1]
    compound_col <- grep("compound|matched", colnames(top_rank_scored), value = TRUE, ignore.case = TRUE)[1]
    
    if (!is.na(mz_col) && !is.na(compound_col)) {
      cat("使用列名 - mz:", mz_col, "compound:", compound_col, "\n")
      top_mz_compounds <- unique(paste(top_rank_scored[[mz_col]], top_rank_scored[[compound_col]], sep = "_"))
      cat("唯一mz-化合物组合数量:", length(top_mz_compounds), "\n")
    } else {
      stop("无法找到mz和化合物列")
    }
  }
  
  # 在强度数据中筛选对应的代谢物
  # 首先检查强度数据的列名
  intensity_mz_col <- grep("Query.Mass|mz|mass", colnames(intensity_data), value = TRUE, ignore.case = TRUE)[1]
  intensity_compound_col <- grep("Matched.Compound|compound|name", colnames(intensity_data), value = TRUE, ignore.case = TRUE)[1]
  
  cat("强度数据使用的列 - mz:", intensity_mz_col, "compound:", intensity_compound_col, "\n")
  
  if (is.na(intensity_mz_col) || is.na(intensity_compound_col)) {
    stop("强度数据中找不到必要的列")
  }
  
  # 创建匹配键
  intensity_data$compound_key <- paste(intensity_data[[intensity_mz_col]], intensity_data[[intensity_compound_col]], sep = "_")
  cat("强度数据中前5个组合:", head(intensity_data$compound_key, 5), "\n")
  
  # 进行匹配
  top_rank_intensity <- intensity_data[intensity_data$compound_key %in% top_mz_compounds, ]
  cat("匹配到的行数:", nrow(top_rank_intensity), "\n")
  
  # 移除临时列
  intensity_data$compound_key <- NULL
  if (nrow(top_rank_intensity) > 0) {
    top_rank_intensity$compound_key <- NULL
  }
  
  return(list(
    scored = top_rank_scored,
    intensity = top_rank_intensity
  ))
}

# 处理评分数据的映射
resolve_scored_compounds_mapping <- function(scored_data, intensity_data, meta_data) {
  if (nrow(intensity_data) == 0) {
    stop("错误: 强度数据为空，无法进行处理")
  }
  
  cat("强度数据行数:", nrow(intensity_data), "\n")
  cat("强度数据列数:", ncol(intensity_data), "\n")
  # 提取m/z值
  mz_values <- intensity_data$Query.Mass
  
  # 识别样本列
  sample_cols <- grep("^(CB|CM|GB|GM|PB|PM)_NEG_\\d+$", colnames(intensity_data), value = TRUE)
  if(length(sample_cols) == 0) {
    sample_cols <- colnames(intensity_data)[4:ncol(intensity_data)]
  }
  
  cat("识别到的样本列:", sample_cols[1:5], "...\n")
  cat("总代谢物数量:", nrow(intensity_data), "\n")
  
  intensity_matrix <- as.matrix(intensity_data[, sample_cols])
  
  # 创建唯一标识符：m/z + 化合物名称 + 最终得分
  row_ids <- paste0(intensity_data$Query.Mass, "_", 
                   intensity_data$Matched.Compound, "_",
                   round(scored_data$Final_Score[match(paste(intensity_data$Query.Mass, intensity_data$Matched.Compound),
                                                     paste(scored_data$mz, scored_data$Matched_Compound))], 3))
  rownames(intensity_matrix) <- make.unique(row_ids)
  
  # 处理元数据
  cat("元数据结构检查:\n")
  cat("维度:", dim(meta_data), "\n")
  cat("列名:", colnames(meta_data), "\n")
  
  # 根据元数据格式处理
  if("SampleID" %in% colnames(meta_data)) {
    sample_ids <- meta_data$SampleID
    rownames(meta_data) <- make.unique(as.character(sample_ids))
    meta_data <- meta_data[, !colnames(meta_data) %in% c("SampleID"), drop = FALSE]
    meta_data <- as.data.frame(t(meta_data))
    colnames(meta_data) <- sample_ids
  } else {
    sample_ids <- meta_data[,1]
    rownames(meta_data) <- make.unique(as.character(sample_ids))
    meta_data <- meta_data[,-1, drop = FALSE]
    meta_data <- as.data.frame(t(meta_data))
    colnames(meta_data) <- sample_ids
  }
  
  cat("处理后的元数据列名:", colnames(meta_data)[1:5], "...\n")
  
  # 样本名匹配
  common_samples <- intersect(sample_cols, colnames(meta_data))
  
  if(length(common_samples) == 0) {
    # 尝试数字匹配
    sample_nums <- gsub("^(CB|CM|GB|GM|PB|PM)_NEG_\\d+$", "", sample_cols)
    meta_nums <- as.character(colnames(meta_data))
    common_nums <- intersect(sample_nums, meta_nums)
    
    if(length(common_nums) > 0) {
      matched_samples <- sample_cols[sample_nums %in% common_nums]
      colnames(meta_data) <- sample_cols[sample_nums %in% common_nums]
      common_samples <- matched_samples
    } else {
      common_samples <- sample_cols
      warning("使用强度数据中的所有样本")
    }
  }
  
  cat("找到", length(common_samples), "个共同样本\n")
  
  # 只使用共同样本
  intensity_matrix <- intensity_matrix[, common_samples, drop = FALSE]
  meta_data <- meta_data[, common_samples, drop = FALSE]
  
  # 添加评分信息
  scoring_info <- scored_data[match(intensity_data$Query.Mass, scored_data$mz), 
                            c("Final_Score", "MSMS_Score", "Technical_Score")]
  
  cat("使用", nrow(intensity_matrix), "个高质量代谢物进行分析\n")
  
  return(list(
    intensity_matrix = intensity_matrix,
    metadata = meta_data,
    scored_info = scored_data,
    feature_names = rownames(intensity_matrix),
    mz_to_compound_mapping = data.frame(
      mz = intensity_data$Query.Mass,
      compound = intensity_data$Matched.Compound,
      final_score = scoring_info$Final_Score,
      msms_score = scoring_info$MSMS_Score,
      row_id = rownames(intensity_matrix)
    )
  ))
}

# 执行ANOVA分析（仅限高质量代谢物）
perform_anova_analysis_top_rank <- function(processed_data, thresh, p_cor, topN) {
  
  intensity_data <- processed_data$intensity_matrix
  meta_data <- processed_data$metadata
  
  # 筛选研究样本
  study_samples <- as.data.frame(t(meta_data))
  
  # 确保样本匹配
  common_samples <- intersect(rownames(study_samples), colnames(intensity_data))
  if(length(common_samples) == 0) {
    stop("错误: 没有找到匹配的样本")
  }
  
  study_samples <- study_samples[common_samples, ]
  norm_data <- t(intensity_data[, common_samples, drop = FALSE])
  
  # 提取因子变量
  cat("设置分析因子...\n")
  
  # 确保提取的是向量
  group_vec <- as.vector(unlist(study_samples$group))
  time_vec <- as.vector(unlist(study_samples$Timepoint))
  subject_vec <- as.vector(unlist(study_samples$humanID))
  
  facA <- as.factor(group_vec)
  facB <- as.factor(time_vec)
  sbj <- as.factor(subject_vec)
  
  cat("分组水平:", levels(facA), "\n")
  cat("时间点水平:", levels(facB), "\n")
  cat("受试者数量:", length(unique(sbj)), "\n")
  cat("代谢物数量:", ncol(norm_data), "\n")
  
  # 由于已经筛选了高质量代谢物，不再需要topN筛选
  analysis_data <- norm_data
  
  # 移除有缺失值的代谢物
  complete_metabs <- apply(analysis_data, 2, function(x) !any(is.na(x)))
  analysis_data <- analysis_data[, complete_metabs, drop = FALSE]
  
  if(ncol(analysis_data) == 0) {
    stop("错误: 没有可用的代谢物数据进行ANOVA分析")
  }
  
  cat("分析", ncol(analysis_data), "个高质量代谢物...\n")
  
  # 执行ANOVA分析
  cat("执行ANOVA分析...\n")
  
  # 预分配结果矩阵
  aov_results <- matrix(NA, nrow = ncol(analysis_data), ncol = 6)
  rownames(aov_results) <- colnames(analysis_data)
  colnames(aov_results) <- c("Group_F", "Group_p", "Time_F", "Time_p", "Interaction_F", "Interaction_p")
  
  successful_analyses <- 0
  
  for (i in 1:ncol(analysis_data)) {
    tryCatch({
      # 创建数据框
      df <- data.frame(
        value = as.numeric(analysis_data[, i]),
        group = facA,
        time = facB,
        subject = sbj
      )
      
      # 移除缺失值
      df <- df[complete.cases(df), ]
      
      if (nrow(df) < 3) next
      
      # 使用基础aov函数
      aov_model <- aov(value ~ group * time + Error(subject/time), data = df)
      aov_summary <- summary(aov_model)
      
      # 提取结果
      group_F <- NA; group_p <- NA
      time_F <- NA; time_p <- NA
      inter_F <- NA; inter_p <- NA
      
      # 安全提取组效应
      if(!is.null(aov_summary$`Error: subject`)) {
        group_F <- aov_summary$`Error: subject`[[1]]$`F value`[1]
        group_p <- aov_summary$`Error: subject`[[1]]$`Pr(>F)`[1]
      }
      
      # 安全提取时间和交互效应
      if(!is.null(aov_summary$`Error: subject:time`)) {
        time_F <- aov_summary$`Error: subject:time`[[1]]$`F value`[1]
        time_p <- aov_summary$`Error: subject:time`[[1]]$`Pr(>F)`[1]
        inter_F <- aov_summary$`Error: subject:time`[[1]]$`F value`[2]
        inter_p <- aov_summary$`Error: subject:time`[[1]]$`Pr(>F)`[2]
      }
      
      aov_results[i, ] <- c(group_F, group_p, time_F, time_p, inter_F, inter_p)
      successful_analyses <- successful_analyses + 1
      
    }, error = function(e) {
      # 忽略错误，继续下一个代谢物
    })
    
    # 显示进度
    if (i %% 100 == 0) {
      cat("已完成", i, "/", ncol(analysis_data), "个代谢物分析\n")
    }
  }
  
  cat("成功分析", successful_analyses, "个代谢物\n")
  
  # 移除分析失败的行
  complete_cases <- complete.cases(aov_results)
  aov_results <- aov_results[complete_cases, , drop = FALSE]
  
  if (nrow(aov_results) == 0) {
    stop("错误: 没有代谢物成功完成ANOVA分析")
  }
  
  # 进行p值校正
  cat("进行p值校正...\n")
  
  # 安全提取p值列
  p_value_columns <- aov_results[, c(2, 4, 6), drop = FALSE]
  
  # 检查p值列是否有效
  if(nrow(p_value_columns) == 0) {
    stop("错误: 没有有效的p值进行校正")
  }
  
  # 进行p值校正
  adj_p <- apply(p_value_columns, 2, function(pvals) {
    # 移除NA值
    pvals_clean <- pvals[!is.na(pvals)]
    if(length(pvals_clean) == 0) {
      return(rep(NA, length(pvals)))
    }
    p.adjust(pvals_clean, method = p_cor)
  })
  
  # 合并结果
  final_results <- cbind(
    aov_results[, 1:2, drop = FALSE], adj_p[, 1],
    aov_results[, 3:4, drop = FALSE], adj_p[, 2],
    aov_results[, 5:6, drop = FALSE], adj_p[, 3]
  )
  
  colnames(final_results) <- c(
    "Group_F", "Group_p_raw", "Group_p_adj",
    "Time_F", "Time_p_raw", "Time_p_adj",
    "Interaction_F", "Interaction_p_raw", "Interaction_p_adj"
  )
  
  return(list(
    results = final_results,
    design = list(group_levels = levels(facA), time_levels = levels(facB))
  ))
}

# 计算表达趋势
calculate_expression_trends_scored <- function(intensity_data, meta_data) {
  
  cat("计算高质量代谢物的表达趋势...\n")
  
  # 从参数获取配置
  two_groups <- snakemake@params$two_groups
  group1 <- snakemake@params$group1
  group2 <- snakemake@params$group2
  
  # 如果使用两分组模式，执行原有逻辑
  if (two_groups) {
    # 提取每个组的样本
    group1_samples <- colnames(meta_data)[meta_data["group", ] == group1]
    group2_samples <- colnames(meta_data)[meta_data["group", ] == group2]
    
    cat("使用两分组模式\n")
    cat("使用的组别:", group1, "vs", group2, "\n")
    cat(group1, "样本数:", length(group1_samples), "\n")
    cat(group2, "样本数:", length(group2_samples), "\n")
    
    trends <- data.frame(
      Metabolite = character(),
      Mean_Cranberry = numeric(),
      Mean_Placebo = numeric(),
      FoldChange = numeric(),
      Log2FC = numeric(),
      Direction = character(),
      stringsAsFactors = FALSE
    )
    
    valid_count <- 0
    
    # 计算所有代谢物 - 原有逻辑保持不变
    for(i in 1:nrow(intensity_data)) {
      metabolite <- rownames(intensity_data)[i]
      
      # 直接提取数据
      cranberry_values <- intensity_data[i, group1_samples]
      placebo_values <- intensity_data[i, group2_samples]
      
      # 转换为数值
      cranberry_numeric <- as.numeric(cranberry_values)
      placebo_numeric <- as.numeric(placebo_values)
      
      # 计算平均值
      mean_cranberry <- mean(cranberry_numeric, na.rm = TRUE)
      mean_placebo <- mean(placebo_numeric, na.rm = TRUE)
      
      # 简单有效性判断
      if(is.na(mean_cranberry) || is.na(mean_placebo)) {
        next
      }
      
      # 计算FoldChange
      if(mean_placebo == 0) {
        fold_change <- ifelse(mean_cranberry == 0, 1, Inf)
      } else {
        fold_change <- mean_cranberry / mean_placebo
      }
      
      # 计算Log2FC
      if(is.infinite(fold_change)) {
        log2fc <- ifelse(fold_change > 0, 10, -10)
      } else if(fold_change <= 0) {
        log2fc <- -10
      } else {
        log2fc <- log2(fold_change)
      }
      
      # 确定方向
      if(fold_change > 1) {
        direction <- "Up in Cranberry"
      } else if(fold_change < 1) {
        direction <- "Up in Placebo"
      } else {
        direction <- "No change"
      }
      
      trends <- rbind(trends, data.frame(
        Metabolite = metabolite,
        Mean_Cranberry = mean_cranberry,
        Mean_Placebo = mean_placebo,
        FoldChange = fold_change,
        Log2FC = log2fc,
        Direction = direction
      ))
      
      valid_count <- valid_count + 1
    }
    
    cat("=== 最终结果 ===\n")
    cat("总代谢物数量:", nrow(intensity_data), "\n")
    cat("有效代谢物数量:", valid_count, "\n")
    
    return(trends)
    
  } else {
    # 多分组模式 - 新增逻辑
    cat("使用多分组模式\n")
    
    # 获取多分组配置
    multi_groups <- snakemake@params$multi_groups
    
    # 创建结果数据框 - 包含所有组的平均值
    trends <- data.frame(Metabolite = rownames(intensity_data))
    
    # 为每个组计算平均值
    for(group in multi_groups) {
      group_samples <- colnames(meta_data)[meta_data["group", ] == group]
      cat(group, "样本数:", length(group_samples), "\n")
      
      # 计算该组的平均值
      group_means <- apply(intensity_data[, group_samples, drop = FALSE], 1, 
                          function(x) mean(as.numeric(x), na.rm = TRUE))
      
      trends[[paste0("Mean_", group)]] <- group_means
    }
    
    cat("=== 多分组分析结果 ===\n")
    cat("总代谢物数量:", nrow(intensity_data), "\n")
    cat("分析组别数量:", length(multi_groups), "\n")
    
    return(trends)
  }
}

# 生成结果（高质量代谢物）
generate_results_top_rank <- function(anova_results, processed_data, thresh) {
  
  final_results <- anova_results$results
  intensity_data <- processed_data$intensity_matrix
  meta_data <- processed_data$metadata
  scored_info <- processed_data$scored_info
  
  # 检查结果是否有效
  if(is.null(final_results) || nrow(final_results) == 0) {
    stop("错误: 没有可用的ANOVA结果")
  }
  
  # 计算表达趋势
  cat("计算表达趋势...\n")
  expression_trends <- calculate_expression_trends_scored(intensity_data, meta_data)
  
  # 合并表达趋势到结果中
  final_results_with_trend <- merge(final_results, expression_trends, by.x = "row.names", by.y = "Metabolite")
  rownames(final_results_with_trend) <- final_results_with_trend$Row.names
  final_results_with_trend <- final_results_with_trend[, -1]
  
  # 添加评分信息
  scoring_cols <- c("Final_Score", "MSMS_Score", "Technical_Score")
  for(col in scoring_cols) {
    if(col %in% colnames(scored_info)) {
      final_results_with_trend[[col]] <- scored_info[match(
        sapply(strsplit(rownames(final_results_with_trend), "_"), function(x) x[1]),
        scored_info$mz), col]
    }
  }
  
  # 清理数据
  final_results_with_trend <- clean_data_for_plotting(final_results_with_trend)
  
  # 1. 保存详细结果
  write.csv(final_results_with_trend, "ANOVA_Results_TopRank_Detailed.csv")
  
  # 2. 生成摘要统计
  sig_group <- sum(final_results_with_trend[, "Group_p_adj"] <= thresh, na.rm = TRUE)
  sig_time <- sum(final_results_with_trend[, "Time_p_adj"] <= thresh, na.rm = TRUE)
  sig_interaction <- sum(final_results_with_trend[, "Interaction_p_adj"] <= thresh, na.rm = TRUE)
  
  summary_df <- data.frame(
    Effect_Type = c("Group", "Time", "Interaction"),
    Significant_Features = c(sig_group, sig_time, sig_interaction),
    Percentage = round(c(sig_group, sig_time, sig_interaction) / nrow(final_results_with_trend) * 100, 1),
    Total_Features = nrow(final_results_with_trend)
  )
  
  write.csv(summary_df, "ANOVA_Results_Summary_TopRank.csv")
  
  # 3. 生成显著特征列表（包含表达方向和评分）
  generate_significant_features_with_scoring(final_results_with_trend, thresh)
  
  # 4. 生成火山图
  cat("生成火山图...\n")
  generate_volcano_plots_scored(final_results_with_trend, thresh)
  
  cat("结果文件已生成：\n")
  cat("- ANOVA_Results_TopRank_Detailed.csv: 详细ANOVA结果（高质量代谢物）\n")
  cat("- ANOVA_Results_Summary_TopRank.csv: 结果摘要\n")
  cat("- Significant_Features_*.csv: 显著特征列表（含表达方向和评分）\n")
  cat("- Volcano_Plots_*.pdf: 火山图\n")
}

# 清理数据函数
clean_data_for_plotting <- function(data) {
  cat("清理数据用于绘图...\n")
  
  # 检查数据质量
  cat("数据维度:", dim(data), "\n")
  cat("NA值统计:\n")
  print(colSums(is.na(data)))
  
  # 处理NA值
  data_clean <- data[complete.cases(data[, c("Group_p_adj", "Log2FC")]), ]
  
  # 处理无限值
  data_clean <- data_clean[is.finite(data_clean$Log2FC), ]
  data_clean <- data_clean[is.finite(data_clean$Group_p_adj), ]
  
  # 处理p值为0的情况（设为最小值）
  if(any(data_clean$Group_p_adj == 0, na.rm = TRUE)) {
    min_p <- min(data_clean$Group_p_adj[data_clean$Group_p_adj > 0], na.rm = TRUE)
    data_clean$Group_p_adj[data_clean$Group_p_adj == 0] <- min_p / 10
  }
  
  # 限制Log2FC的范围（避免极端值影响绘图）
  data_clean$Log2FC <- pmin(pmax(data_clean$Log2FC, -10), 10)
  
  cat("清理后数据维度:", dim(data_clean), "\n")
  cat("移除的行数:", nrow(data) - nrow(data_clean), "\n")
  
  return(data_clean)
}

# 生成显著特征列表（含表达方向和评分）
generate_significant_features_with_scoring <- function(final_results, thresh) {
  
  for (effect in c("group", "time", "interaction")) {
    if (effect == "group") {
      sig_idx <- final_results[, "Group_p_adj"] <= thresh
      p_col <- "Group_p_adj"
      f_col <- "Group_F"
    } else if (effect == "time") {
      sig_idx <- final_results[, "Time_p_adj"] <= thresh
      p_col <- "Time_p_adj"
      f_col <- "Time_F"
    } else {
      sig_idx <- final_results[, "Interaction_p_adj"] <= thresh
      p_col <- "Interaction_p_adj"
      f_col <- "Interaction_F"
    }
    
    if (sum(sig_idx, na.rm = TRUE) > 0) {
      sig_features <- data.frame(
        Feature = rownames(final_results)[sig_idx],
        mz = sapply(strsplit(rownames(final_results)[sig_idx], "_"), function(x) x[1]),
        Compound = sapply(strsplit(rownames(final_results)[sig_idx], "_"), function(x) paste(x[2], collapse="_")),
        Final_Score = if("Final_Score" %in% colnames(final_results)) round(final_results[sig_idx, "Final_Score"], 3) else NA,
        MSMS_Score = if("MSMS_Score" %in% colnames(final_results)) round(final_results[sig_idx, "MSMS_Score"], 3) else NA,
        F_value = round(final_results[sig_idx, f_col], 3),
        Adjusted_p = format.pval(final_results[sig_idx, p_col], digits = 3),
        FoldChange = round(final_results[sig_idx, "FoldChange"], 3),
        Log2FC = round(final_results[sig_idx, "Log2FC"], 3),
        Direction = final_results[sig_idx, "Direction"]
      )
      write.csv(sig_features, paste0("Significant_Features_", effect, "_with_scoring.csv"), row.names = FALSE)
    }
  }
}

# 生成火山图（高质量代谢物）
generate_volcano_plots_scored <- function(final_results, thresh) {
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  
  cat("生成高质量代谢物火山图...\n")
  
  # 创建数据框用于绘图
  plot_data <- final_results
  
  # 设置显著性标记
  plot_data$Significant <- plot_data$Group_p_adj <= thresh
  plot_data$Direction_Color <- ifelse(plot_data$Log2FC > 0, "Up", "Down")
  plot_data$Direction_Color[!plot_data$Significant] <- "Not Significant"
  
  # 添加评分信息用于点的大小
  if("Final_Score" %in% colnames(plot_data)) {
    plot_data$PointSize <- scales::rescale(plot_data$Final_Score, to = c(1, 4))
  } else {
    plot_data$PointSize <- 2
  }
  
  # 只选择显著的点进行标记
  sig_data <- plot_data[plot_data$Significant, ]
  cat("显著代谢物数量:", nrow(sig_data), "\n")
  
  if(nrow(sig_data) == 0) {
    cat("没有显著代谢物可标记\n")
    return()
  }
  
  # 生成火山图
  p <- ggplot(plot_data, aes(x = Log2FC, y = -log10(Group_p_adj))) +
    geom_point(aes(color = Direction_Color, size = PointSize), alpha = 0.7) +
    scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Significant" = "gray80")) +
    scale_size_continuous(range = c(1, 4)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", alpha = 0.5) +
    geom_hline(yintercept = -log10(thresh), linetype = "dashed", color = "blue", alpha = 0.5) +
    labs(title = "Volcano Plot: Cranberry vs Placebo (Top Rank Metabolites)",
         x = "Log2 Fold Change (Cranberry/Placebo)", 
         y = "-log10(Adjusted p-value)") +
    theme_minimal() +
    theme(legend.position = "none")
  
  # 为显著代谢物添加标签
  if(nrow(sig_data) > 0) {
    p <- p + geom_text_repel(
      data = sig_data,
      aes(label = sapply(strsplit(rownames(sig_data), "_"), function(x) x[2])),
      size = snakemake@params$label_size,
      max_overlaps = snakemake@params$max_label_overlaps,
      box_padding = snakemake@params$box_padding,
      point_padding = snakemake@params$point_padding,
      segment_size = snakemake@params$segment_size,
      segment_alpha = snakemake@params$segment_alpha,
      min_segment_length = snakemake@params$min_segment_length,
      force = snakemake@params$force,
      force_pull = snakemake@params$force_pull,
      max_time = snakemake@params$max_time,
      max_iter = snakemake@params$max_iter,
      direction = snakemake@params$direction,
      seed = snakemake@params$seed
    )
  }
  
  # 保存为高分辨率大图
  ggsave("Volcano_Plot_TopRank.pdf", p, width = 16, height = 12, dpi = 300)
  cat("火山图生成成功: Volcano_Plot_TopRank.pdf\n")
  
  # 同时生成PNG版本方便预览
  ggsave("Volcano_Plot_TopRank.png", p, width = 16, height = 12, dpi = 150)
  cat("PNG预览图生成成功: Volcano_Plot_TopRank.png\n")
  
  return(p)
}

# 运行分析
cat("开始基于评分结果的ANOVA分析...\n")
tryCatch({
  results <- perform_repeated_anova_analysis_scored() 
  cat("分析成功完成！\n")
}, error = function(e) {
  cat("分析失败:", e$message, "\n")
  cat("详细错误信息:\n")
  print(e)
})
# ==================== 创建完成标记 ====================
cat("创建完成标记文件...\n")

# 使用 Snakemake 的输出路径
base_dir <- snakemake@output$anova_result_dir
complete_file <- snakemake@output$complete_file_11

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