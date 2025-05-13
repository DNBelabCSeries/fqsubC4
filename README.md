# fqsubC4 - Fastq区域提取工具

这是一个用于从FASTQ文件中提取特定区域序列并重新拼接的工具。

## 功能特点

- 从FASTQ文件中提取一个或多个指定区域
- 支持gzip压缩的输入和输出文件
- 流式处理架构，内存占用低
- 多线程并行处理
- 保持原始记录顺序
- 实时显示进度和处理统计信息

## 安装

### 从源代码编译

确保您已安装Rust和Cargo，然后执行：

```bash
git clone https://github.com/yourusername/fqsubC4.git
cd fqsubC4
cargo build --release
```

编译后的可执行文件将位于`target/release/fqsubC4`。

## 使用方法

```
Fastq Region Extractor 0.1.1
Extracts regions from FASTQ sequences

USAGE:
    fqsubC4 --input <FILE> --output <FILE> --regions <REGIONS> [OPTIONS]

OPTIONS:
    -h, --help                   打印帮助信息
    -i, --input <FILE>           输入FASTQ文件
    -o, --output <FILE>          输出FASTQ文件
    -r, --regions <REGIONS>      要提取的区域列表，用逗号分隔 (例如: 7:16,23:32,38:47)
    -t, --threads <THREADS>      用于处理的线程数 (默认: 可用CPU核心数)
    -b, --batch-size <SIZE>      批处理大小 (默认: 5000)
    --buffer-size <SIZE>         处理缓冲区大小 (默认: 20)
    -V, --version                打印版本信息
```

## 示例

提取序列中的多个区域并将它们拼接在一起：

```bash
./fqsubC4 -i input.fastq -o output.fastq -r 7:16,23:32,38:47
```

处理gzip压缩的文件：

```bash
./fqsubC4 -i input.fastq.gz -o output.fastq.gz -r 7:16,23:32,38:47
```

指定线程数和批处理大小：

```bash
./fqsubC4 -i input.fastq -o output.fastq -r 7:16,23:32,38:47 -t 8 -b 10000
```

## 区域格式

区域格式为`起始位置:结束位置`，位置从1开始计数。例如，`7:16`表示从第7个碱基到第16个碱基（包括第16个）。

多个区域用逗号分隔，例如`7:16,23:32,38:47`。

## 工作原理

该工具采用流式处理架构以高效处理大型FASTQ文件：

1. **读取线程**：主线程负责读取FASTQ记录并将它们分批发送给处理线程
2. **处理线程**：多个线程并行处理记录批次，提取指定区域并重新拼接
3. **写入线程**：单独的线程负责按原始顺序写入处理后的结果

这种架构有以下优点：
- 避免一次加载整个文件到内存，适合处理超大文件
- 通过流水线并行化提高处理效率
- 确保输出记录保持原始顺序

## 性能优化

- **批处理大小**：通过`--batch-size`参数调整，控制每批处理的记录数量
  - 较大的批处理大小可能提高吞吐量但增加内存使用
  - 较小的批处理大小可减少内存使用但可能降低吞吐量
- **线程数**：通过`--threads`参数调整处理线程数量
  - 通常应设置为CPU核心数或略高
- **缓冲区大小**：通过`--buffer-size`参数调整处理缓冲区大小
  - 增加可以提高吞吐量但增加内存使用

## 注意事项

- 输出文件的格式（是否压缩）由文件扩展名决定，`.gz`表示gzip压缩
- 处理超大文件时，可能需要减小批处理大小以减少内存使用 