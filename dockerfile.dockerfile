FROM continuumio/miniconda3:latest
ENV MAMBA_DOWNLOAD_THREADS=1

# 设置维护者信息
LABEL maintainer="jiajhu"
LABEL description="代谢组学分析工作流"
LABEL version="1.0"

# 设置工作目录
WORKDIR /app

RUN conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/conda-forge/ && \
    conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/bioconda/ && \
    conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/main/ && \
    conda config --set show_channel_urls yes

# 安装 Mamba
RUN conda install -y -n base -c conda-forge mamba

# 设置工作目录
WORKDIR /app

# 复制文件
COPY envs/ ./envs/
COPY snakefile ./
COPY analysis_workflow/ ./analysis_workflow/
COPY databases/ ./databases/
COPY ThermoRawFileParser_file/ ./ThermoRawFileParser_file/

# 预下载常见问题包
RUN mamba install --download-only -y gcc_impl_linux-64=10.4.0=h5231bdf_19

# 分步创建所有环境（带重试）
RUN mamba env create -f envs/peak_detection.yaml || \
    (echo "重试 peak_detection..." && sleep 30 && mamba clean -y --all && mamba env create -f envs/peak_detection.yaml)
    
RUN mamba env create -f envs/batch_effect.yaml || \
    (echo "重试 batch_effect..." && sleep 30 && mamba clean -y --all && mamba env create -f envs/batch_effect.yaml)
    
RUN mamba env create -f envs/heatmap.yaml || \
    (echo "重试 heatmap..." && sleep 30 && mamba clean -y --all && mamba env create -f envs/heatmap.yaml)

# 在base环境中安装snakemake（用于管理工作流）
RUN conda install -c bioconda -c conda-forge snakemake -y

# 创建必要的目录
RUN mkdir -p /app/config /app/raw_data /app/results

# 设置环境变量，将snakemake元数据放在/tmp下
ENV SNAKEMAKE_TEMPDIR=/tmp/.snakemake

# 验证所有环境都已创建
RUN echo "=== 验证环境创建 ===" && \
    conda env list && \
    echo "=== 各环境包数量 ===" && \
    conda run -n peak_detection conda list | wc -l && \
    conda run -n batch_effect conda list | wc -l && \
    conda run -n heatmap conda list | wc -l

# 设置默认命令
CMD ["sh", "-c", "cd /app && snakemake --snakefile snakefile --configfile config/config.yaml --cores all --notemp"]