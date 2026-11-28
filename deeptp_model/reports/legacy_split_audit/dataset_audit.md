# DeepTP 数据集与测试集审计

- 数据行数：26,217
- 唯一序列数：26,200
- 重复行数：17
- 标签冲突序列数：17
- 跨数据划分序列数：9

## 当前划分

- train: 18,351
- validation: 3,933
- test: 3,933

## 精确序列跨划分重叠

- train–validation: 3 个序列
- train–test: 6 个序列
- validation–test: 0 个序列

## 结论

当前划分存在完全相同序列跨划分，不能视为无泄漏测试集。建议删除或人工裁决标签冲突序列后，按唯一序列重新分层划分。

冲突明细：`conflicting_sequences.csv`
