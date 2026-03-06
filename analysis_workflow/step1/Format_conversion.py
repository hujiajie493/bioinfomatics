import os
import numpy as np
import traceback
import sys
import time
import resource
import subprocess
import h5py
import logging
from tqdm import tqdm

# 设置日志记录
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler("/app/results/step1/format_conversion.log"),
        logging.StreamHandler()
    ]
)

def log_memory_usage(message=""):
    """记录内存使用情况"""
    usage = resource.getrusage(resource.RUSAGE_SELF)
    mem_mb = usage.ru_maxrss / 1024  
    logging.info(f"{message}内存使用: {mem_mb:.2f} MB")
    return mem_mb

def convert_raw_to_mzml(raw_file_path, output_dir, thermo_parser_path, test_mode=True, batch_size=10):
    """
    将 .raw 文件或文件夹转换为 .mzML 文件
    """
    try:
        # 确保参数是正确类型
        raw_file_path = str(raw_file_path)
        output_dir = str(output_dir)
        thermo_parser_path = str(thermo_parser_path)
        test_mode = bool(test_mode)
        batch_size = int(batch_size)
        
        logging.info(f"convert_raw_to_mzml参数: test_mode={test_mode}, batch_size={batch_size}")
        
        # 确保输出目录存在
        os.makedirs(output_dir, exist_ok=True)
        
        # 检查输入路径是否存在
        if not os.path.exists(raw_file_path):
            logging.error(f"输入路径不存在: {raw_file_path}")
            return None
        
        # 获取所有RAW文件
        if os.path.isdir(raw_file_path):
            raw_files = [f for f in os.listdir(raw_file_path) if f.endswith('.raw')]
            raw_files = [os.path.join(raw_file_path, f) for f in raw_files]
        else:
            raw_files = [raw_file_path]
        
        if not raw_files:
            logging.error("未找到任何RAW文件")
            return None
        
        logging.info(f"找到 {len(raw_files)} 个RAW文件，开始分批处理...")
        
        # 分批处理
        success_count = 0
        for i in range(0, len(raw_files), batch_size):
            batch_files = raw_files[i:i+batch_size]
            logging.info(f"处理批次 {i//batch_size + 1}/{(len(raw_files)-1)//batch_size + 1}: {len(batch_files)} 个文件")
    
            for raw_file in tqdm(batch_files, desc="转换RAW文件"):
                try:
                    if test_mode:
                        # 直接调用包装脚本，不使用 env
                        command = [
                            thermo_parser_path,  # 这里直接是包装脚本路径
                            '-i', raw_file,
                            '-o', output_dir,
                            '-f', '1'  
                        ]
                    else:
                        command = [
                            'apptainer', 'exec',
                            '--bind', f'{os.path.dirname(raw_file)}:/input',
                            '--bind', f'{output_dir}:/output',
                            '/app/thermorawfileparser.sif',
                            'ThermoRawFileParser',
                            '-i', f'/input/{os.path.basename(raw_file)}',
                            '-o', '/output',
                            '-f', '1' 
                        ]
                    
                    # 添加调试信息
                    logging.info(f"使用的程序路径: {thermo_parser_path}")
                    logging.info(f"转换文件: {os.path.basename(raw_file)}")
                    logging.info(f"完整命令: {' '.join(command)}")
                    log_memory_usage("转换前")
                    
                    # 执行命令
                    result = subprocess.run(
                        command,
                        stdout=subprocess.PIPE,
                        stderr=subprocess.PIPE,
                        text=True,
                        timeout=3600
                    )
                    
                    log_memory_usage("转换后")
                    
                    if result.returncode != 0:
                        error_msg = result.stderr or result.stdout
                        logging.error(f"转换失败: {error_msg}")
                        with open("./conversion_errors.log", "a") as f:
                            f.write(f"文件: {raw_file}\n错误: {error_msg}\n\n")
                    else:
                        success_count += 1
                        logging.info(f"转换成功: {os.path.basename(raw_file)}")
                        
                except subprocess.TimeoutExpired:
                    logging.error(f"转换超时: {os.path.basename(raw_file)}")
                except Exception as e:
                    logging.error(f"处理文件时出错 {os.path.basename(raw_file)}: {str(e)}")
        
        logging.info(f"转换完成: {success_count}/{len(raw_files)} 个文件成功")
        return output_dir if success_count > 0 else None
    
    except Exception as e:
        logging.error(f"转换过程中出错: {str(e)}")
        logging.error(traceback.format_exc())
        return None

def extract_mzml_data(mzml_file_path):
    """从单个 mzML 文件中提取质谱数据（全量扫描）"""
    try:
        import pymzml
        
        logging.info(f"提取数据从: {os.path.basename(mzml_file_path)}")
        
        run = pymzml.run.Reader(mzml_file_path, build_index_from_scratch=True)
        
        all_mz = []
        all_intensity = []
        all_rt = []
        
        for spectrum in run:
            if spectrum.ms_level == 1:
                # 获取保留时间（单位：分钟）
                rt = spectrum.scan_time_in_minutes()
                
                # 收集所有扫描的数据（全量扫描，不进行范围限制）
                all_mz.append(spectrum.mz)
                all_intensity.append(spectrum.i)
                all_rt.append(np.full(len(spectrum.mz), rt))  # 为每个m/z点填充相同的rt值
        
        if not all_mz:
            logging.warning(f"在 {os.path.basename(mzml_file_path)} 中未找到MS1级别光谱")
            return np.array([]), np.array([]), np.array([])
        
        # 合并所有扫描的数据
        combined_mz = np.concatenate(all_mz)
        combined_intensity = np.concatenate(all_intensity)
        combined_rt = np.concatenate(all_rt)
        
        logging.info(f"提取完成: {len(combined_mz)} 个数据点从 {os.path.basename(mzml_file_path)}")
        return combined_mz, combined_intensity, combined_rt
        
    except Exception as e:
        logging.error(f"提取数据时出错: {str(e)}")
        logging.error(traceback.format_exc())
        return np.array([]), np.array([]), np.array([])
    finally:
        log_memory_usage(f"读取mzML文件 {os.path.basename(mzml_file_path)} 后")

def process_single_file(mzml_path, hdf5_output_dir):
    """处理单个mzML文件（全量扫描）"""
    try:
        # 提取单个mzML文件的数据（全量扫描）
        mz, intensity, rt = extract_mzml_data(mzml_path)
        
        if len(mz) == 0:
            logging.warning(f"未提取到有效数据 - {os.path.basename(mzml_path)}")
            return False
        
        # 生成对应的HDF5文件名
        base_name = os.path.splitext(os.path.basename(mzml_path))[0]
        hdf5_file_path = os.path.join(hdf5_output_dir, f"{base_name}.h5")
        
        # 保存为 HDF5 格式
        with h5py.File(hdf5_file_path, 'w') as f:
            f.create_dataset('mz', data=mz, compression='gzip', compression_opts=9)
            f.create_dataset('intensity', data=intensity, compression='gzip', compression_opts=9)
            f.create_dataset('rt', data=rt, compression='gzip', compression_opts=9)
        
        logging.info(f"数据已保存到 HDF5 文件: {os.path.basename(hdf5_file_path)}")
        return True
        
    except Exception as e:
        logging.error(f"处理文件失败 {os.path.basename(mzml_path)}: {str(e)}")
        return False

def extract_and_save_data(raw_file_path, output_dir, output_dir_hdf5, thermo_parser_path, test_mode=True, batch_size=5):
    """
    处理 RAW 文件：先转换为 mzML，然后为每个 mzML 文件提取数据并保存为单独的 HDF5（全量扫描）
    """
    # 转换为 mzML
    mzml_dir = convert_raw_to_mzml(raw_file_path, output_dir, thermo_parser_path, test_mode, batch_size)
    if not mzml_dir:
        return False
    
    # 获取所有 mzML 文件
    mzml_files = [os.path.join(mzml_dir, f) for f in os.listdir(mzml_dir) if f.endswith('.mzML')]
    if not mzml_files:
        logging.error(f"在 {mzml_dir} 中未找到任何 mzML 文件")
        return False
    
    logging.info(f"找到 {len(mzml_files)} 个 mzML 文件，开始提取数据...")
    
    # 创建HDF5输出目录
    hdf5_output_dir = os.path.join(output_dir_hdf5, "hdf5_data")
    os.makedirs(hdf5_output_dir, exist_ok=True)
    
    # 分批处理mzML文件
    success_count = 0
    for i in range(0, len(mzml_files), batch_size):
        batch_files = mzml_files[i:i+batch_size]
        logging.info(f"处理批次 {i//batch_size + 1}/{(len(mzml_files)-1)//batch_size + 1}: {len(batch_files)} 个文件")
        
        for mzml_file in tqdm(batch_files, desc="提取mzML数据"):
            if process_single_file(mzml_file, hdf5_output_dir):
                success_count += 1
    
    if success_count == 0:
        logging.error("所有文件均未成功处理")
        return False
    
    logging.info(f"成功处理 {success_count}/{len(mzml_files)} 个文件")
    return True

def main():
    # ========== 参数设置 ==========
    try:
        # 尝试使用 snakemake 对象（当作为 script: 运行时）
        logging.info("检测到 snakemake 对象，使用 script 模式")
        
        # 输入是文件列表，取第一个文件的目录作为输入目录
        raw_files_input = snakemake.input.raw_data
        if isinstance(raw_files_input, list) and len(raw_files_input) > 0:
            raw_file_path = os.path.dirname(str(raw_files_input[0]))
        else:
            raw_file_path = str(raw_files_input)
        
        # 输出目录从输出文件中提取
        mzml_output_dir = os.path.dirname(str(snakemake.output.mzml_files[0]))
        hdf5_output_dir = os.path.dirname(os.path.dirname(str(snakemake.output.hdf5_files[0])))
        
        # 获取参数 - 添加类型转换
        thermo_parser_path = str(snakemake.params.thermo_parser_path)
        
        # 布尔值和数值参数也需要转换
        test_mode = bool(snakemake.params.test_mode)
        raw_batch_size = int(snakemake.params.raw_batch_size)
        mzml_batch_size = int(snakemake.params.mzml_batch_size)
        
        complete_file_path = str(snakemake.output.complete_file_1)
        
    except NameError:
        # 当作为 shell: 命令运行时，从配置文件获取参数
        logging.info("未检测到 snakemake 对象，使用 shell 模式，从配置文件读取参数")
        
        import yaml
        
        # 读取配置文件
        try:
            with open('/app/config/config.yaml', 'r') as f:
                config = yaml.safe_load(f)
        except Exception as e:
            logging.error(f"无法读取配置文件: {str(e)}")
            sys.exit(1)
        
        # 从配置文件构建路径
        raw_file_path = config["PATHS_CORES"]["RAW_DATA"]
        mzml_output_dir = config["PATHS_CORES"]["OUTPUT_ROOT"] + "/step1/raw-data-mzml"
        hdf5_output_dir = config["PATHS_CORES"]["OUTPUT_ROOT"] + "/step1/raw-data-HDF5"
        
        thermo_parser_path = config["ThermoRawFileParser_PATH"]["SOFTWARE_PATH"]
        test_mode = config["Format_conversion"]["test_mode"]
        raw_batch_size = config["Format_conversion"]["raw_batch_size"]
        mzml_batch_size = config["Format_conversion"]["mzml_batch_size"]
        
        complete_file_path = config["PATHS_CORES"]["OUTPUT_ROOT"] + "/step1/complete.txt"
        
        # 确保输出目录存在
        os.makedirs(mzml_output_dir, exist_ok=True)
        os.makedirs(hdf5_output_dir, exist_ok=True)
        os.makedirs(os.path.dirname(complete_file_path), exist_ok=True)
    
    # 全量扫描模式
    logging.info("全量扫描模式：处理所有数据")
    
    # 记录参数值用于调试
    logging.info(f"参数值: test_mode={test_mode}, raw_batch_size={raw_batch_size}, "
                f"mzml_batch_size={mzml_batch_size}")
    
    # 记录开始时间
    start_time = time.time()
    
    # 保存提取的数据（全量扫描）
    success = extract_and_save_data(
        raw_file_path=raw_file_path,
        output_dir=mzml_output_dir,
        output_dir_hdf5=hdf5_output_dir,
        thermo_parser_path=thermo_parser_path,
        test_mode=test_mode,
        batch_size=raw_batch_size
    )
    
    # 记录总耗时
    end_time = time.time()
    total_time = end_time - start_time
    logging.info(f"总处理时间: {total_time:.2f} 秒 ({total_time/3600:.2f} 小时)")
    
    if success:
        # 创建完成文件
        with open(complete_file_path, 'w') as f:
            f.write("处理完成时间: " + time.strftime("%Y-%m-%d %H:%M:%S"))
        logging.info("处理完成!")
        sys.exit(0)
    else:
        logging.error("处理失败!")
        sys.exit(1)

if __name__ == "__main__":
    main()