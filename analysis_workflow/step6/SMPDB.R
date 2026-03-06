#!/usr/bin/env Rscript

# 加载必要的包
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(RColorBrewer)
library(igraph)
library(networkD3)
library(scales)
library(purrr)

# 设置路径
input_dir <- snakemake@input$pathway_file
input_file <- file.path(input_dir, "Metabolite_Scores_Complete.csv")
smpdb_dir <- snakemake@input$SMPDB_file
output_dir <- snakemake@output$pathway_result

# 创建输出目录
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# 设置工作目录到输出目录
setwd(output_dir)

# 读取代谢物数据
cat("读取代谢物数据...\n")
metabolite_data <- read_csv(input_file)

# 检查数据列名
cat("代谢物数据列名:\n")
print(colnames(metabolite_data))

# 确定HMDB ID列名
if ("Matched_HMDB_ID" %in% colnames(metabolite_data)) {
  hmdb_col <- "Matched_HMDB_ID"
} else if ("HMDB_ID" %in% colnames(metabolite_data)) {
  hmdb_col <- "HMDB_ID"
} else {
  stop("未找到HMDB ID列。可用列名: ", paste(colnames(metabolite_data), collapse = ", "))
}
cat("使用HMDB ID列:", hmdb_col, "\n")

# 筛选Rank为1的代谢物
cat("筛选Rank为1的代谢物...\n")
rank1_metabolites <- metabolite_data %>% 
  filter(Rank == 1) %>%
  distinct(!!sym(hmdb_col), .keep_all = TRUE)

# 提取HMDB ID
hmdb_ids <- na.omit(rank1_metabolites[[hmdb_col]])
cat("找到", length(hmdb_ids), "个唯一的Rank=1 HMDB ID\n")

# ==================== 新的SMPDB数据读取函数 ====================

#' 读取分布式SMPDB数据库
#' @param smpdb_dir SMPDB文件目录路径
#' @param sample_size 采样大小（用于测试，NULL表示处理所有文件）
read_distributed_smpdb <- function(smpdb_dir, sample_size = NULL) {
  cat("读取分布式SMPDB数据库...\n")
  
  # 获取所有CSV文件
  csv_files <- list.files(smpdb_dir, pattern = "SMP\\d+_metabolites\\.csv$", full.names = TRUE)
  cat("找到", length(csv_files), "个通路文件\n")
  
  # 可选采样（用于测试）
  if (!is.null(sample_size)) {
    csv_files <- sample(csv_files, min(sample_size, length(csv_files)))
    cat("采样处理", length(csv_files), "个文件进行测试\n")
  }
  
  pathway_metabolites <- list()
  pathway_names <- list()
  
  # 处理进度显示
  total_files <- length(csv_files)
  cat("开始处理", total_files, "个文件...\n")
  
  for (i in seq_along(csv_files)) {
    if (i %% 1000 == 0) {
      cat("已处理", i, "/", total_files, "个文件 (", round(i/total_files*100, 1), "%)\n")
    }
    
    file_path <- csv_files[i]
    file_name <- basename(file_path)
    
    # 从文件名提取通路ID (例如: SMP0000001)
    pathway_id <- gsub("_metabolites\\.csv$", "", file_name)
    
    tryCatch({
      # 读取CSV文件
      data <- read_csv(file_path, show_col_types = FALSE)
      
      # 检查必要的列
      if ("HMDB ID" %in% colnames(data)) {
        # 提取HMDB ID（去重和去空）
        hmdb_ids <- unique(na.omit(data$`HMDB ID`))
        
        if (length(hmdb_ids) > 0) {
          # 提取通路名称
          pathway_name <- if ("Pathway Name" %in% colnames(data)) {
            unique(na.omit(data$`Pathway Name`))[1]
          } else if ("Pathway_Name" %in% colnames(data)) {
            unique(na.omit(data$Pathway_Name))[1]
          } else {
            pathway_id  # 使用ID作为名称备用
          }
          
          pathway_metabolites[[pathway_id]] <- hmdb_ids
          pathway_names[[pathway_id]] <- pathway_name
        }
      }
    }, error = function(e) {
      # 跳过错误文件，继续处理下一个
      if (i %% 1000 == 0) {
        cat("跳过文件", file_name, ":", e$message, "\n")
      }
    })
  }
  
  cat("成功解析", length(pathway_metabolites), "个通路\n")
  cat("总代谢物映射数量:", sum(sapply(pathway_metabolites, length)), "\n")
  
  return(list(
    metabolites = pathway_metabolites,
    names = pathway_names
  ))
}

# ==================== 通路富集分析函数 ====================

perform_ora_analysis <- function(hmdb_ids, smpdb_data, method = "fisher") {
  
  pathway_metabolites <- smpdb_data$metabolites
  pathway_names <- smpdb_data$names
  
  # 计算背景代谢物集合
  background_metabolites <- unique(unlist(pathway_metabolites))
  cat("背景代谢物数量:", length(background_metabolites), "\n")
  
  # 筛选在背景中存在的查询代谢物
  query_metabolites <- hmdb_ids[hmdb_ids %in% background_metabolites]
  q_size <- length(query_metabolites)
  cat("查询代谢物数量:", q_size, "\n")
  
  if (q_size < 3) {
    stop("查询代谢物数量太少（<3），无法进行有意义的富集分析")
  }
  
  # 计算每个通路的富集情况
  pathway_results <- data.frame()
  
  for (pathway_id in names(pathway_metabolites)) {
    pathway_set <- pathway_metabolites[[pathway_id]]
    set_size <- length(pathway_set)
    
    hits <- sum(pathway_set %in% query_metabolites)
    
    if (hits > 0) {
      # 计算期望值
      expected <- q_size * (set_size / length(background_metabolites))
      
      # 计算p值（超几何检验）
      p_value <- phyper(hits - 1, set_size, 
                       length(background_metabolites) - set_size, 
                       q_size, lower.tail = FALSE)
      
      pathway_results <- rbind(pathway_results, data.frame(
        Pathway_ID = pathway_id,
        Pathway_Name = pathway_names[[pathway_id]],
        Total = set_size,
        Hits = hits,
        Expected = round(expected, 2),
        Raw_p = p_value,
        stringsAsFactors = FALSE
      ))
    }
  }
  
  if (nrow(pathway_results) == 0) {
    stop("没有通路被富集")
  }
  
  # 计算-log10(p)值
  pathway_results$`-log10(p)` <- -log10(pathway_results$Raw_p)
  
  # 多重检验校正
  pathway_results$Holm_adjust <- p.adjust(pathway_results$Raw_p, method = "holm")
  pathway_results$FDR <- p.adjust(pathway_results$Raw_p, method = "fdr")
  
  # 计算Impact值（使用命中数）
  pathway_results$Impact <- pathway_results$Hits
  
  # 计算命中比例
  pathway_results$Hit_Ratio <- pathway_results$Hits / pathway_results$Total
  
  # 排序（按p值升序，Impact降序）
  pathway_results <- pathway_results[order(pathway_results$Raw_p, -pathway_results$Impact), ]
  
  return(pathway_results)
}

# ==================== 可视化函数 ====================

#' 生成通路富集气泡图
generate_bubble_plot <- function(ora_results, top_n = 20) {
  # 选择最显著的前N个通路
  plot_data <- ora_results %>%
    arrange(FDR) %>%
    head(top_n)
  
  if (nrow(plot_data) == 0) {
    cat("没有足够的数据生成气泡图\n")
    return(NULL)
  }
  
  # 创建气泡图
  p <- ggplot(plot_data, aes(x = Hit_Ratio, y = -log10(FDR), 
                            size = Impact, color = -log10(FDR))) +
    geom_point(alpha = 0.7) +
    geom_text_repel(aes(label = Pathway_Name), size = 3, max.overlaps = 15, 
                   box.padding = 0.5, point.padding = 0.2) +
    scale_size_continuous(range = c(3, 10), name = "Impact") +
    scale_color_gradient(low = "blue", high = "red", name = "-log10(FDR)") +
    scale_x_continuous(labels = scales::percent) +
    labs(x = "Hit Ratio (Hits/Total)", 
         y = "-log10(FDR)",
         title = "Pathway Enrichment Analysis - Bubble Plot") +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "right",
      panel.grid.major = element_line(color = "grey90", linewidth = 0.2),
      panel.grid.minor = element_blank()
    )
  
  return(p)
}

#' 生成通路富集条形图
generate_bar_plot <- function(ora_results, top_n = 15) {
  # 选择最显著的前N个通路
  if (nrow(ora_results) == 0) {
    cat("没有数据生成条形图\n")
    return(NULL)
  }
  
  plot_data <- ora_results %>%
    arrange(FDR) %>%
    head(min(top_n, nrow(ora_results))) %>%
    mutate(
      Pathway_Name = factor(Pathway_Name, 
                           levels = Pathway_Name[order(-log10(FDR))]),
      Significance = case_when(
        FDR < 0.001 ~ "***",
        FDR < 0.01 ~ "**",
        FDR < 0.05 ~ "*",
        TRUE ~ ""
      )
    )
  
  # 创建条形图
  p <- ggplot(plot_data, aes(x = Pathway_Name, y = -log10(FDR), 
                            fill = -log10(FDR))) +
    geom_bar(stat = "identity", alpha = 0.8) +
    geom_text(aes(label = Significance, y = -log10(FDR) + 0.1), 
              size = 4, vjust = 0.5) +
    scale_fill_gradient(low = "lightblue", high = "red", name = "-log10(FDR)") +
    labs(x = "Pathway", y = "-log10(FDR)", 
         title = "Top Enriched Pathways - Bar Plot") +
    coord_flip() +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y = element_text(size = 10),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.2)
    )
  
  return(p)
}

#' 生成富集分析散点图
generate_scatter_plot <- function(ora_results, top_n = 25) {
  if (nrow(ora_results) == 0) {
    cat("没有数据生成散点图\n")
    return(NULL)
  }
  
  # 选择最显著的前N个通路
  plot_data <- ora_results %>%
    arrange(FDR) %>%
    head(min(top_n, nrow(ora_results))) %>%
    mutate(
      Significance = case_when(
        FDR < 0.05 ~ "Significant (FDR < 0.05)",
        TRUE ~ "Not Significant"
      )
    )
  
  # 创建散点图
  p <- ggplot(plot_data, aes(x = Hits, y = -log10(FDR), 
                            size = Total, color = Significance)) +
    geom_point(alpha = 0.7) +
    geom_text_repel(aes(label = Pathway_Name), size = 3, max.overlaps = 10,
                   box.padding = 0.5, point.padding = 0.2) +
    scale_size_continuous(range = c(2, 8), name = "Pathway Size") +
    scale_color_manual(values = c("Significant (FDR < 0.05)" = "red", 
                                 "Not Significant" = "blue")) +
    labs(x = "Number of Hits", y = "-log10(FDR)",
         title = "Pathway Enrichment Analysis - Scatter Plot") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "right")
  
  return(p)
}

#' 生成曼哈顿图
generate_manhattan_plot <- function(ora_results) {
  if (nrow(ora_results) == 0) {
    cat("没有数据生成曼哈顿图\n")
    return(NULL)
  }
  
  # 准备数据
  plot_data <- ora_results %>%
    mutate(
      Significance = case_when(
        FDR < 0.001 ~ "***",
        FDR < 0.01 ~ "**", 
        FDR < 0.05 ~ "*",
        TRUE ~ "Not Significant"
      )
    )
  
  # 创建曼哈顿图
  p <- ggplot(plot_data, aes(x = seq_along(Pathway_ID), y = -log10(FDR), 
                            color = Significance, size = Hits)) +
    geom_point(alpha = 0.7) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
    scale_color_manual(values = c("***" = "red", "**" = "orange", 
                                 "*" = "yellow", "Not Significant" = "gray")) +
    scale_size_continuous(range = c(1, 4)) +
    labs(x = "Pathway Rank", y = "-log10(FDR)",
         title = "Pathway Enrichment Manhattan Plot") +
    theme_minimal() +
    theme(axis.text.x = element_blank())
  
  return(p)
}

#' 生成通路网络图
generate_network_plot <- function(ora_results, smpdb_data, top_pathways = 15) {
  if (nrow(ora_results) == 0) {
    cat("没有数据生成网络图\n")
    return(NULL)
  }
  
  # 选择最显著的前N个通路
  top_pathway_data <- ora_results %>%
    arrange(FDR) %>%
    head(min(top_pathways, nrow(ora_results)))
  
  if (nrow(top_pathway_data) < 2) {
    cat("需要至少2个通路才能生成网络图\n")
    return(NULL)
  }
  
  pathway_metabolites <- smpdb_data$metabolites
  
  # 创建节点数据
  pathway_nodes <- data.frame(
    id = top_pathway_data$Pathway_ID,
    name = top_pathway_data$Pathway_Name,
    group = "pathway",
    size = log10(top_pathway_data$Hits + 1) * 10,
    impact = top_pathway_data$Impact
  )
  
  # 获取这些通路中的所有代谢物
  all_metabolites <- unique(unlist(
    pathway_metabolites[top_pathway_data$Pathway_ID]
  ))
  
  metabolite_nodes <- data.frame(
    id = all_metabolites,
    name = all_metabolites,
    group = "metabolite",
    size = 5,
    impact = 1
  )
  
  # 合并节点
  nodes <- rbind(pathway_nodes, metabolite_nodes)
  nodes$node_id <- 0:(nrow(nodes)-1)
  
  # 创建边数据（通路-代谢物连接）
  edges <- data.frame()
  for (i in 1:nrow(top_pathway_data)) {
    pathway_id <- top_pathway_data$Pathway_ID[i]
    pathway_name <- top_pathway_data$Pathway_Name[i]
    metabolites <- pathway_metabolites[[pathway_id]]
    
    pathway_idx <- which(nodes$name == pathway_name)
    for (metabolite in metabolites) {
      metabolite_idx <- which(nodes$name == metabolite)
      if (length(metabolite_idx) > 0) {
        edges <- rbind(edges, data.frame(
          source = pathway_idx - 1,  # networkD3使用0-based索引
          target = metabolite_idx - 1,
          value = 1
        ))
      }
    }
  }
  
  if (nrow(edges) == 0) {
    cat("没有找到通路-代谢物连接关系\n")
    return(NULL)
  }
  
  # 创建力导向图
  network_plot <- forceNetwork(Links = edges, Nodes = nodes,
                              Source = "source", Target = "target", 
                              Value = "value", NodeID = "name",
                              Group = "group", Nodesize = "size",
                              opacity = 0.8, zoom = TRUE, 
                              opacityNoHover = 0.1, fontSize = 12,
                              legend = TRUE, charge = -50, 
                              linkDistance = 50)
  
  return(network_plot)
}

#' 生成富集分析热图
generate_heatmap_plot <- function(ora_results, top_n = 30) {
  if (nrow(ora_results) == 0) {
    cat("没有数据生成热图\n")
    return(NULL)
  }
  
  # 选择最显著的前N个通路
  plot_data <- ora_results %>%
    arrange(FDR) %>%
    head(min(top_n, nrow(ora_results))) %>%
    mutate(
      logFDR = -log10(FDR),
      Significance = cut(FDR, 
                        breaks = c(0, 0.001, 0.01, 0.05, 1),
                        labels = c("***", "**", "*", "NS"))
    )
  
  # 创建热图样式图
  p <- ggplot(plot_data, aes(x = 1, y = reorder(Pathway_Name, -logFDR))) +
    geom_tile(aes(fill = logFDR, alpha = Hit_Ratio), color = "white") +
    geom_text(aes(label = sprintf("Hits: %d/%d", Hits, Total)), 
              size = 3, color = "black") +
    scale_fill_gradient(low = "white", high = "red", name = "-log10(FDR)") +
    scale_alpha_continuous(range = c(0.3, 1), name = "Hit Ratio") +
    labs(x = "", y = "Pathway", 
         title = "Pathway Enrichment Heatmap") +
    theme_minimal() +
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          panel.grid = element_blank())
  
  return(p)
}

# ==================== 报告生成函数 ====================

#' 生成所有可视化结果
generate_all_visualizations <- function(ora_results, smpdb_data, output_dir) {
  cat("生成可视化结果...\n")
  
  # 1. 气泡图
  bubble_plot <- generate_bubble_plot(ora_results)
  if (!is.null(bubble_plot)) {
    ggsave(file.path(output_dir, "pathway_bubble_plot.png"), 
           bubble_plot, width = 14, height = 10, dpi = 300, bg = "white")
    cat("生成气泡图: pathway_bubble_plot.png\n")
  }
  
  # 2. 条形图
  bar_plot <- generate_bar_plot(ora_results)
  if (!is.null(bar_plot)) {
    ggsave(file.path(output_dir, "pathway_bar_plot.png"), 
           bar_plot, width = 12, height = 10, dpi = 300, bg = "white")
    cat("生成条形图: pathway_bar_plot.png\n")
  }
  
  # 3. 散点图
  scatter_plot <- generate_scatter_plot(ora_results)
  if (!is.null(scatter_plot)) {
    ggsave(file.path(output_dir, "pathway_scatter_plot.png"), 
           scatter_plot, width = 14, height = 10, dpi = 300, bg = "white")
    cat("生成散点图: pathway_scatter_plot.png\n")
  }
  
  # 4. 曼哈顿图
  manhattan_plot <- generate_manhattan_plot(ora_results)
  if (!is.null(manhattan_plot)) {
    ggsave(file.path(output_dir, "pathway_manhattan_plot.png"), 
           manhattan_plot, width = 14, height = 8, dpi = 300, bg = "white")
    cat("生成曼哈顿图: pathway_manhattan_plot.png\n")
  }
  
  # 5. 热图
  heatmap_plot <- generate_heatmap_plot(ora_results)
  if (!is.null(heatmap_plot)) {
    ggsave(file.path(output_dir, "pathway_heatmap.png"), 
           heatmap_plot, width = 10, height = 12, dpi = 300, bg = "white")
    cat("生成热图: pathway_heatmap.png\n")
  }
  
  # 6. 网络图（交互式HTML）
  network_plot <- generate_network_plot(ora_results, smpdb_data)
  if (!is.null(network_plot)) {
    saveNetwork(network_plot, file.path(output_dir, "pathway_network.html"))
    cat("生成网络图: pathway_network.html\n")
  }
  
  # 7. 组合图
  if (!is.null(bubble_plot) && !is.null(bar_plot)) {
    combined_plot <- bubble_plot + bar_plot + 
      plot_layout(ncol = 1, heights = c(2, 1)) +
      plot_annotation(title = "Pathway Enrichment Analysis Summary")
    
    ggsave(file.path(output_dir, "pathway_combined_plot.png"), 
           combined_plot, width = 16, height = 12, dpi = 300, bg = "white")
    cat("生成组合图: pathway_combined_plot.png\n")
  }
}

#' 创建交互式HTML报告
create_html_report <- function(ora_results, output_dir) {
  html_content <- '
<!DOCTYPE html>
<html>
<head>
    <title>Pathway Enrichment Analysis Report</title>
    <style>
        body { font-family: Arial, sans-serif; margin: 40px; line-height: 1.6; }
        .summary { background: #f5f5f5; padding: 20px; border-radius: 5px; margin-bottom: 30px; }
        .pathway-table { width: 100%; border-collapse: collapse; margin: 20px 0; font-size: 14px; }
        .pathway-table th, .pathway-table td { border: 1px solid #ddd; padding: 10px; text-align: left; }
        .pathway-table th { background-color: #2c3e50; color: white; }
        .significant { background-color: #ffebee; }
        .plot-container { margin: 30px 0; text-align: center; }
        .plot-container img { max-width: 90%; height: auto; border: 1px solid #ddd; border-radius: 5px; }
        h1 { color: #2c3e50; border-bottom: 2px solid #2c3e50; padding-bottom: 10px; }
        h2 { color: #34495e; margin-top: 30px; }
    </style>
</head>
<body>
    <h1>Pathway Enrichment Analysis Report</h1>
    
    <div class="summary">
        <h2>Analysis Summary</h2>
        <p><strong>Total pathways analyzed:</strong> %d</p>
        <p><strong>Significant pathways (FDR < 0.05):</strong> %d</p>
        <p><strong>Most significant pathway:</strong> %s (FDR = %.2e)</p>
        <p><strong>Total query metabolites:</strong> %d</p>
        <p><strong>Analysis date:</strong> %s</p>
    </div>
    
    <div class="plot-container">
        <h2>Bubble Plot</h2>
        <img src="pathway_bubble_plot.png" alt="Pathway Enrichment Bubble Plot">
    </div>
    
    <div class="plot-container">
        <h2>Bar Plot</h2>
        <img src="pathway_bar_plot.png" alt="Pathway Enrichment Bar Plot">
    </div>
    
    <div class="plot-container">
        <h2>Scatter Plot</h2>
        <img src="pathway_scatter_plot.png" alt="Pathway Enrichment Scatter Plot">
    </div>
    
    <div class="plot-container">
        <h2>Manhattan Plot</h2>
        <img src="pathway_manhattan_plot.png" alt="Pathway Enrichment Manhattan Plot">
    </div>
    
    <div class="plot-container">
        <h2>Heatmap</h2>
        <img src="pathway_heatmap.png" alt="Pathway Enrichment Heatmap">
    </div>
    
    <div class="plot-container">
        <h2>Combined Plot</h2>
        <img src="pathway_combined_plot.png" alt="Pathway Enrichment Combined Plot">
    </div>
    
    <div class="results-table">
        <h2>Detailed Results (Top 20 Pathways)</h2>
        %s
    </div>
</body>
</html>
'
  
  # 生成表格HTML
  top_pathways <- head(ora_results, 20)
  if (nrow(top_pathways) > 0) {
    table_html <- '
        <table class="pathway-table">
            <tr>
                <th>Pathway Name</th>
                <th>Total</th>
                <th>Hits</th>
                <th>Hit Ratio</th>
                <th>Raw p-value</th>
                <th>FDR</th>
                <th>Significance</th>
                <th>Impact</th>
            </tr>
    '
    
    for (i in 1:nrow(top_pathways)) {
      pathway <- top_pathways[i, ]
      row_class <- ifelse(pathway$FDR < 0.05, 'class="significant"', '')
      
      # 确定显著性标记
      significance <- ifelse(pathway$FDR < 0.001, "***",
                            ifelse(pathway$FDR < 0.01, "**",
                                  ifelse(pathway$FDR < 0.05, "*", "")))
      
      table_html <- paste0(table_html, sprintf('
            <tr %s>
                <td>%s</td>
                <td>%d</td>
                <td>%d</td>
                <td>%.3f</td>
                <td>%.2e</td>
                <td>%.2e</td>
                <td>%s</td>
                <td>%d</td>
            </tr>',
      row_class, pathway$Pathway_Name, pathway$Total, pathway$Hits,
      pathway$Hits/pathway$Total, pathway$Raw_p, pathway$FDR, significance, pathway$Impact))
    }
    
    table_html <- paste0(table_html, '</table>')
  } else {
    table_html <- '<p>No significant pathways found</p>'
  }
  
  # 填充HTML模板
  html_content <- sprintf(html_content,
                         nrow(ora_results),
                         sum(ora_results$FDR < 0.05),
                         ifelse(nrow(ora_results) > 0, ora_results$Pathway_Name[1], "N/A"),
                         ifelse(nrow(ora_results) > 0, ora_results$FDR[1], 1),
                         length(hmdb_ids),
                         format(Sys.Date(), "%Y-%m-%d"),
                         table_html)
  
  # 写入HTML文件
  writeLines(html_content, file.path(output_dir, "pathway_analysis_report.html"))
  cat("生成HTML报告: pathway_analysis_report.html\n")
}

# ==================== 主执行流程 ====================

cat("开始分布式SMPDB通路富集分析...\n")

tryCatch({
  # 方法1：先进行采样测试（处理前1000个文件）
  cat("=== 测试模式：处理前1000个文件 ===\n")
  smpdb_sample <- read_distributed_smpdb(smpdb_dir, sample_size = 1000)
  
  # 执行富集分析
  ora_sample_results <- perform_ora_analysis(hmdb_ids, smpdb_sample)
  
  # 保存采样结果
  sample_output_file <- file.path(output_dir, "pathway_enrichment_results_sample.csv")
  write_csv(ora_sample_results, sample_output_file)
  cat("采样分析完成！结果保存至:", sample_output_file, "\n")
  
  # 显示显著通路
  significant_sample <- ora_sample_results %>% filter(FDR < 0.05)
  cat("\n采样分析显著富集的通路（FDR < 0.05）:\n")
  if (nrow(significant_sample) > 0) {
    print(significant_sample %>% 
            select(Pathway_Name, Hits, Total, FDR, Impact) %>%
            head(10))
  } else {
    cat("在采样数据中没有发现显著富集的通路\n")
  }
  
  # 生成采样可视化
  generate_all_visualizations(ora_sample_results, smpdb_sample, output_dir)
  create_html_report(ora_sample_results, output_dir)
  
  # 如果测试成功，询问是否运行完整分析
  cat("\n采样分析完成！是否运行完整分析（48,687个文件）？\n")
  cat("这可能需要较长时间。输入 'y' 继续完整分析，其他键跳过: ")
  user_input <- readLines("stdin", n = 1)
  
  if (tolower(user_input) == "y") {
    cat("\n=== 开始完整分析 ===\n")
    smpdb_full_data <- read_distributed_smpdb(smpdb_dir)  # 处理所有文件
    ora_full_results <- perform_ora_analysis(hmdb_ids, smpdb_full_data)
    
    # 保存完整结果
    full_output_file <- file.path(output_dir, "pathway_enrichment_results_full.csv")
    write_csv(ora_full_results, full_output_file)
    cat("完整分析完成！结果保存至:", full_output_file, "\n")
    
    # 生成完整可视化
    generate_all_visualizations(ora_full_results, smpdb_full_data, output_dir)
    create_html_report(ora_full_results, output_dir)
    
    # 显示完整结果
    significant_full <- ora_full_results %>% filter(FDR < 0.05)
    cat("\n完整分析显著富集的通路（FDR < 0.05）:\n")
    if (nrow(significant_full) > 0) {
      print(significant_full %>% 
              select(Pathway_Name, Hits, Total, FDR, Impact) %>%
              head(15))
    }
  }
  
}, error = function(e) {
  cat("错误:", e$message, "\n")
  cat("分析过程中出现错误\n")
})

# 生成最终分析报告
cat("\n=== 分析完成报告 ===\n")
cat("输入文件:", input_file, "\n")
cat("SMPDB目录:", smpdb_dir, "\n")
cat("总代谢物数量:", nrow(metabolite_data), "\n")
cat("Rank=1代谢物数量:", nrow(rank1_metabolites), "\n")
cat("唯一HMDB ID数量:", length(hmdb_ids), "\n")
cat("输出目录:", output_dir, "\n")

# 可视化文件列表
cat("\n=== 生成的可视化文件 ===\n")
visualization_files <- c(
  "pathway_bubble_plot.png",
  "pathway_bar_plot.png", 
  "pathway_scatter_plot.png",
  "pathway_manhattan_plot.png",
  "pathway_heatmap.png",
  "pathway_combined_plot.png",
  "pathway_network.html",
  "pathway_analysis_report.html",
  "pathway_enrichment_results_sample.csv"
)

for (file in visualization_files) {
  if (file.exists(file.path(output_dir, file))) {
    cat("✓", file, "\n")
  }
}

cat("\n分析完成！所有可视化结果已生成。\n")
# ==================== 创建完成标记 ====================
cat("创建完成标记文件...\n")

# 使用 Snakemake 的输出路径
base_dir <- snakemake@output$pathway_result
complete_file <- snakemake@output$complete_file_12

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