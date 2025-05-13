# fqsubC4 - Fastq区域提取工具

这是一个用于从FASTQ文件中提取特定区域序列并重新拼接的工具。

## 功能特点

- 从FASTQ文件中提取一个或多个指定区域
- 支持gzip压缩的输入和输出文件
- 多线程处理以提高速度
- 保持原始记录顺序
- 显示进度条和处理统计信息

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
    fqsubC4 --input <FILE> --output <FILE> --regions <REGIONS>

OPTIONS:
    -h, --help                 打印帮助信息
    -i, --input <FILE>         输入FASTQ文件
    -o, --output <FILE>        输出FASTQ文件
    -r, --regions <REGIONS>    要提取的区域列表，用逗号分隔 (例如: 7:16,23:32,38:47)
    -V, --version              打印版本信息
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

## 区域格式

区域格式为`起始位置:结束位置`，位置从1开始计数。例如，`7:16`表示从第7个碱基到第16个碱基（包括第16个）。

多个区域用逗号分隔，例如`7:16,23:32,38:47`。

## 注意事项

- 本工具会在内存中加载整个FASTQ文件，所以处理超大文件时请确保有足够的内存。
- 输出文件的格式（是否压缩）由文件扩展名决定，`.gz`表示gzip压缩。 