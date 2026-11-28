# DeepTP 数据集与测试集审计

- 数据行数：26,217
- 唯一序列数：26,200
- 重复行数：17
- 标签冲突序列数：17
- 跨数据划分序列数：0

## 当前划分

- train: 18,329
- validation: 3,927
- test: 3,927

## 精确序列跨划分重叠

- train–validation: 0 个序列
- train–test: 0 个序列
- validation–test: 0 个序列

## 结论

当前划分在完全相同序列层面未发现 train/validation/test 重叠。源数据仍包含标签冲突序列；若它们未被划分文件引用，则应在方法中报告排除规则。

冲突明细：`conflicting_sequences.csv`
