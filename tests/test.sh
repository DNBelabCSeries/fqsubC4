#!/bin/bash

# 进入项目根目录
cd "$(dirname "$0")/.."

# 编译项目
cargo build

# 测试基本功能
echo "测试基本功能 - 提取区域 1:10,21:30"
./target/debug/fqsubC4 -i tests/test_data/sample.fastq -o tests/test_data/output.fastq -r 1:10,21:30

# 显示结果
echo "输出结果:"
cat tests/test_data/output.fastq

# 测试压缩输出
echo -e "\n测试压缩输出 - 提取区域 5:15,25:35"
./target/debug/fqsubC4 -i tests/test_data/sample.fastq -o tests/test_data/output.fastq.gz -r 5:15,25:35

# 显示压缩结果
echo "压缩输出结果:"
zcat tests/test_data/output.fastq.gz

# 清理测试生成的文件
rm -f tests/test_data/output.fastq tests/test_data/output.fastq.gz

echo -e "\n测试完成!" 