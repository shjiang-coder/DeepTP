# DeepTP 测试集检查与源码整理报告

检查目录：`E:\红蚂蚁\03.script\DeepTp_New20260925`

## 结论

该目录**有测试集划分数据**，位于 `new_project/data_split.csv`。当前划分为：

| 划分 | 样本数 | 标签0 | 标签1 |
|---|---:|---:|---:|
| train | 18,351 | 11,446 | 6,905 |
| validation | 3,933 | 2,453 | 1,480 |
| test | 3,933 | 2,453 | 1,480 |

`new_project/evaluation_metrics.csv` 记录的 DeepTP 测试集结果为：Accuracy 0.9491、Specificity 0.9600、Sensitivity 0.9311、MCC 0.8916、AUC 0.9863。

不过，这个测试集仍存在精确序列泄漏：

- 原始数据26,217行、26,200个唯一序列；
- 17个唯一序列具有相反标签，共涉及34行；
- 9个冲突序列跨越不同数据划分；
- 其中6个序列同时出现在train和test，3个同时出现在train和validation。

因此，现有test是一个明确的留出划分，但不能称为严格无泄漏的独立测试集。`RA_BA_peptides.fasta`只有待预测序列、没有真实标签，不属于测试集。

## 已完成的源码整理

新增目录：`DeepTP_source_clean`

主要内容：

- 将模型结构集中到 `src/deeptp/model.py`；
- 将序列校验与22维编码集中到 `src/deeptp/data.py`；
- 独立提供训练、评估和FASTA预测入口；
- 增加数据集重复/冲突/跨划分泄漏审计；
- 增加按唯一序列划分的无精确泄漏数据切分；
- 保留legacy模型、legacy指标和legacy划分，便于复核；
- 新建 `data_split_clean.csv`：删除17个标签冲突序列的34行后，保留26,183个唯一序列；
- 新划分为train 18,329、validation 3,927、test 3,927，三者之间没有完全相同序列重叠。

## 验证状态

- 全部Python源文件通过Python 3.12语法编译检查；
- 数据审计脚本已实际运行；
- clean split已实际生成并复核，train/validation/test精确序列重叠均为0；
- 当前会话环境没有安装PyTorch，因此未重新训练模型。legacy checkpoint已原样保存在整理目录中；使用clean split时必须重新训练，不能沿用legacy测试指标。

详细运行命令见 `DeepTP_source_clean/README.md`。
