import glob
import os

# 定义一些全局变量/配置，方便管理和修改
configfile: "/app/config/config.yaml"
SAMPLES = config["SAMPLES"]

rule all:
    input:
        complete_file_1 = config["PATHS_CORES"]["OUTPUT_ROOT"] + "/step1/complete.txt",
        complete_file_2 = config["PATHS_OTHERS"]["PEAK_DETECTION_RESULT"] + "/complete.txt",
        complete_file_3 = config["PATHS_OTHERS"]["RT_RESULT"] + "/complete.txt",
        complete_file_4 = config["PATHS_OTHERS"]["ALIGNMENT_RESULT"] + "/complete.txt",
        complete_file_5 = config["PATHS_OTHERS"]["IMPUTATION_RESULT"] + "/complete.txt",
        complete_file_6 = config["PATHS_OTHERS"]["Normalisation_RESULT"] + "/complete.txt",
        complete_file_7 = config["PATHS_OTHERS"]["BATCH_RESULT"] + "/complete.txt",
        complete_file_8 = config["PATHS_OTHERS"]["MS2FUN_RESULT"] + "/complete.txt",
        complete_file_9 = config["PATHS_OTHERS"]["SCORE_RESULT"] + "/complete.txt",
        complete_file_10 = config["PATHS_OTHERS"]["PCA_RESULT"] + "/complete.txt",
        complete_file_11 = config["PATHS_OTHERS"]["ANOVA_RESULT"] + "/complete.txt",
        complete_file_12 = config["PATHS_OTHERS"]["SMPDB_RESULT"] + "/complete.txt"

# Step 1: 数据格式转换 (.raw -> .mzML)
# 注意：这里假设每个 .raw 文件会生成一个 .mzML 文件。您可能需要使用 `expand` 函数来处理多个文件。
rule format_conversion:
    input:
        raw_data = expand(config["PATHS_CORES"]["RAW_DATA"] + "/{sample}.raw", sample=SAMPLES)
    output:
        mzml_files = expand(config["PATHS_CORES"]["OUTPUT_ROOT"] + "/step1/raw-data-mzml/{sample}.mzML", sample=SAMPLES),
        hdf5_files = expand(config["PATHS_CORES"]["OUTPUT_ROOT"] + "/step1/raw-data-HDF5/hdf5_data/{sample}.h5", sample=SAMPLES),
        complete_file_1 = config["PATHS_CORES"]["OUTPUT_ROOT"] + "/step1/complete.txt"
    params:
        thermo_parser_path = config["ThermoRawFileParser_PATH"]["SOFTWARE_PATH"], 
        # 传递所有格式转换参数
        test_mode = config["Format_conversion"]["test_mode"],
        raw_batch_size = config["Format_conversion"]["raw_batch_size"],
        mzml_batch_size = config["Format_conversion"]["mzml_batch_size"],
        script_path = config['PATHS_OTHERS']['FORMAT_CONVERSION_SCRIPT']
    shell:
        "conda run -n peak_detection python {params.script_path}"

# Step 2.1: 峰检测
# 此步骤依赖于 Step1 生成的所有 .mzML 文件
rule peak_detection:
    input:
        # 获取 step1 输出目录下所有的 .mzML 文件作为输入
        mzml_files = expand(config["PATHS_CORES"]["OUTPUT_ROOT"] + "/step1/raw-data-mzml/{sample}.mzML", sample=SAMPLES)
    output:
        result_file = directory(config["PATHS_OTHERS"]["PEAK_DETECTION_RESULT"]),
        complete_file_2 = config["PATHS_OTHERS"]["PEAK_DETECTION_RESULT"] + "/complete.txt"
    params:
        ppm = config["PEAK_DETECTION"]["ppm"],
        peakwidth = config["PEAK_DETECTION"]["peakwidth"],
        snthresh = config["PEAK_DETECTION"]["snthresh"],
        prefilter = config["PEAK_DETECTION"]["prefilter"],
        noise = config["PEAK_DETECTION"]["noise"],
        mzdiff = config["PEAK_DETECTION"]["mzdiff"],
        fitgauss = config["PEAK_DETECTION"]["fitgauss"],
        mzCenterFun = config["PEAK_DETECTION"]["mzCenterFun"],
        integrate = config["PEAK_DETECTION"]["integrate"],
        verboseColumns = config["PEAK_DETECTION"]["verboseColumns"],
        #实验设计参数
        # 传递整个GROUPS配置
        groups_config = config["GROUPS"],
        # 传递实验配置
        experiment_config = config["EXPERIMENT"],
        bw = config["PEAK_GROUPING"]["bw"],
        minFraction = config["PEAK_GROUPING"]["minFraction"],
        minSamples = config["PEAK_GROUPING"]["minSamples"],
        binSize = config["PEAK_GROUPING"]["binSize"],
        maxFeatures = config["PEAK_GROUPING"]["maxFeatures"],
        script_path = config['PATHS_OTHERS']['PEAK_DETECTION_SCRIPT']
    shell:
        "conda run -n peak_detection Rscript {params.script_path}"
    

# Step 2.2: RT 校正
rule rt_correction:
    input:
        rt_file = config["PATHS_OTHERS"]["PEAK_DETECTION_RESULT"],
        mzml_files = expand(config["PATHS_CORES"]["OUTPUT_ROOT"] + "/step1/raw-data-mzml/{sample}.mzML", sample=SAMPLES)
    output:
        rt_result_dir = directory(config["PATHS_OTHERS"]["RT_RESULT"]),
        complete_file_3 = config["PATHS_OTHERS"]["RT_RESULT"] + "/complete.txt"
    params:
        script_path = config['PATHS_OTHERS']['RT_SCRIPT']
    shell:
         "conda run -n peak_detection Rscript {params.script_path}"
    

# Step 2.3: 峰对齐
rule peak_alignment:
    input:
        alignment_file = config["PATHS_OTHERS"]["RT_RESULT"],
        design_file = config["PATHS_CORES"]["experimental_design_file"]
    output:
        alignment_result_file = directory(config["PATHS_OTHERS"]["ALIGNMENT_RESULT"]),
        complete_file_4 = config["PATHS_OTHERS"]["ALIGNMENT_RESULT"] + "/complete.txt"
    params:
        bw = config["ALIGNMENT"]["bw"],
        minFraction = config["ALIGNMENT"]["minFraction"],
        minSamples = config["ALIGNMENT"]["minSamples"],
        binSize = config["ALIGNMENT"]["binSize"],
        maxFeatures = config["ALIGNMENT"]["maxFeatures"],
        sleep = config["ALIGNMENT"]["sleep"],
        script_path = config['PATHS_OTHERS']['ALIGNMENT_SCRIPT'] 
    shell:
        "conda run -n peak_detection Rscript {params.script_path}"
    

# Step 2.4: 缺失值填补
rule imputation:
    input:
        imputation_file = config["PATHS_OTHERS"]["ALIGNMENT_RESULT"],
        design_file = config["PATHS_CORES"]["experimental_design_file"]
    output:
        imputation_result_file = directory(config["PATHS_OTHERS"]["IMPUTATION_RESULT"]),
        complete_file_5 = config["PATHS_OTHERS"]["IMPUTATION_RESULT"] + "/complete.txt"
    params:
        script_path = config['PATHS_OTHERS']['IMPUTATION_SCRIPT']
    shell:
        "conda run -n peak_detection Rscript {params.script_path}"

# Step 3.1: 归一化
rule normalisation:
    input:
        normalisation_file = config["PATHS_OTHERS"]["IMPUTATION_RESULT"]
    output:
        normalisation_result_file = directory(config["PATHS_OTHERS"]["Normalisation_RESULT"]),
        complete_file_6 = config["PATHS_OTHERS"]["Normalisation_RESULT"] + "/complete.txt"
    params:
        qc_samples = config["NORMALISATION"]["qc_samples"],
        reference_type = config["NORMALISATION"]["reference_type"],
        intensity_threshold = config["NORMALISATION"]["intensity_threshold"],
        script_path = config['PATHS_OTHERS']['Normalisation_SCRIPT']
    shell:
        "conda run -n batch_effect Rscript {params.script_path}"
    
# Step 3.2: 批次效应校正
rule batch_effect_correction:
    input:
        batch_file = config["PATHS_OTHERS"]["Normalisation_RESULT"],
        design_file = config["PATHS_CORES"]["experimental_design_file"]
    output:
        # 总是输出相同的文件名，脚本内部决定是否进行校正
        batch_result_file = directory(config["PATHS_OTHERS"]["BATCH_RESULT"]),  
        complete_file_7 = config["PATHS_OTHERS"]["BATCH_RESULT"] + "/complete.txt"
    params:
        method = config["BATCH_EFFECT"]["method"],
        script_path = config['PATHS_OTHERS']['BATCH_SCRIPT']
    shell:
        "conda run -n batch_effect Rscript {params.script_path}"


# Step 4.1: 峰注释
rule peak_ms2fun:
    input:
        # 直接使用批次校正规则的输出
        peak_file = config["PATHS_OTHERS"]["BATCH_RESULT"],
        hmdb_file = config["DATABASES"]["HMDB_PATH_1"],
        design_file = config["PATHS_CORES"]["experimental_design_file"]
    output:
        ms2fun_result_file = directory(config["PATHS_OTHERS"]["MS2FUN_RESULT"]),
        complete_file_8 = config["PATHS_OTHERS"]["MS2FUN_RESULT"] + "/complete.txt"
    params:
        script_path = config['PATHS_OTHERS']['MS2FUN_SCRIPT']
    shell:
        "conda run -n batch_effect Rscript {params.script_path}"

# Step 4.2: 化合物评分
rule metabolite_scoring:
    input:
        peak_file = config["PATHS_OTHERS"]["PEAK_DETECTION_RESULT"],
        ms2fun_result_file = config["PATHS_OTHERS"]["MS2FUN_RESULT"],
        mzml_files = expand(config["PATHS_CORES"]["OUTPUT_ROOT"] + "/step1/raw-data-mzml/{sample}.mzML", sample=SAMPLES),
        hmdb_file = glob.glob(config["METABOLITE_SCORING"]["msms_library_dir"] + "/*.xml")
    output:
        scoring_result_file = directory(config["PATHS_OTHERS"]["SCORE_RESULT"]),
        complete_file_9 = config["PATHS_OTHERS"]["SCORE_RESULT"] + "/complete.txt"
    params:
        msms_weight = config["METABOLITE_SCORING"]["msms_weight"],
        max_spectra_to_load = config["METABOLITE_SCORING"]["max_spectra_to_load"],
        test_mode = config["METABOLITE_SCORING"]["TEST_MODE"],
        script_path = config['PATHS_OTHERS']['SCORE_SCRIPT']
    shell:
        "conda run -n batch_effect Rscript {params.script_path}"
    

# Step 5.1: PCA 分析
rule pca_analysis:
    input:
        scoring_result_file = config["PATHS_OTHERS"]["SCORE_RESULT"],
        design_file = config["PATHS_CORES"]["experimental_design_file"],
        ms2fun_result_file_1 = config["PATHS_OTHERS"]["MS2FUN_RESULT"]
    output:
        pca_result_dir = directory(config["PATHS_OTHERS"]["PCA_RESULT"]),
        complete_file_10 = config["PATHS_OTHERS"]["PCA_RESULT"] + "/complete.txt"
    params:
        format = config["PCA_PARAMS"]["format"],
        dpi = config["PCA_PARAMS"]["dpi"],
        width = config["PCA_PARAMS"]["width"],
        pc_num = config["PCA_PARAMS"]["pc_num"],
        meta = config["PCA_PARAMS"]["meta"],
        metaShape = config["PCA_PARAMS"]["metaShape"],
        sample_name = config["SAMPLES"],
        script_path = config['PATHS_OTHERS']['PCA_SCRIPT']
    shell:
        "conda run -n heatmap Rscript {params.script_path}"
    

# Step 5.2: 差异分析 (ANOVA)
rule anova_analysis:
    input:
        scoring_file = config["PATHS_OTHERS"]["SCORE_RESULT"],
        ms2fun_result_file_2 = config["PATHS_OTHERS"]["MS2FUN_RESULT"],
        design_file = config["PATHS_CORES"]["experimental_design_file"]
    output:
        anova_result_dir = directory(config["PATHS_OTHERS"]["ANOVA_RESULT"]),
        complete_file_11 = config["PATHS_OTHERS"]["ANOVA_RESULT"] + "/complete.txt"
    params:
        thresh = config["ANOVA_PARAMS"]["thresh"],
        p_cor = config["ANOVA_PARAMS"]["p_cor"],
        topN = config["ANOVA_PARAMS"]["topN"],
        group1 = config["ANOVA_PARAMS"]["group1"],
        group2 = config["ANOVA_PARAMS"]["group2"],
        size = config["ANOVA_PARAMS"]["size"],
        max_overlaps = config["ANOVA_PARAMS"]["max_overlaps"],
        box_padding = config["ANOVA_PARAMS"]["box_padding"],
        point_padding = config["ANOVA_PARAMS"]["point_padding"],
        segment_size = config["ANOVA_PARAMS"]["segment_size"],
        segment_alpha = config["ANOVA_PARAMS"]["segment_alpha"],
        min_segment_length = config["ANOVA_PARAMS"]["min_segment_length"],
        force = config["ANOVA_PARAMS"]["force"],
        force_pull = config["ANOVA_PARAMS"]["force_pull"],
        max_time = config["ANOVA_PARAMS"]["max_time"],
        max_iter = config["ANOVA_PARAMS"]["max_iter"],
        direction = config["ANOVA_PARAMS"]["direction"],
        seed = config["ANOVA_PARAMS"]["seed"],
        two_groups = config["ANOVA_PARAMS"]["two_groups"],
        multi_groups = config["ANOVA_PARAMS"]["multi_groups"],
        script_path = config['PATHS_OTHERS']['ANOVA_SCRIPT']
    
    shell:
        "conda run -n heatmap Rscript {params.script_path}"
    

# Step 6: 代谢通路分析
rule pathway_analysis:
    input:
        pathway_file = config["PATHS_OTHERS"]["SCORE_RESULT"],
        SMPDB_file = glob.glob(config["DATABASES"]["SMPDB_PATH"] + "/*.csv")
    output:
        pathway_result = directory(config["PATHS_OTHERS"]["SMPDB_RESULT"]),
        complete_file_12 = config["PATHS_OTHERS"]["SMPDB_RESULT"] + "/complete.txt"
    params:
        script_path = config['PATHS_OTHERS']['SMPDB_SCRIPT']
    shell:
        "conda run -n heatmap Rscript {params.script_path}"