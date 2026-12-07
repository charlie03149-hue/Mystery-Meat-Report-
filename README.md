# Bristol 食源性疾病模拟序列分析

这是一次课堂模拟练习，使用 100 条细菌 DNA 序列，来源标记为八个虚构餐饮店（outlet_01–outlet_08）。这不是现实中的暴发调查。分析把序列分成五组，并对每组的一条代表序列做蛋白质相似性和系统树比较。一个保守基因只能提供初步分类线索，不能单独证明致病或确认感染来源。

## 文件在哪里

- `data/sequences_by_outlet/`：按店铺分类的输入 FASTA 文件。
- `scripts/`：课堂中使用过的 Bash、R 和 Python/Biopython 操作脚本。
- `results/`：合并序列、比对、分组表、BLASTP 摘要、图和系统树。
- `操作步骤_中文.md`：逐步操作记录。
- `report/report.md`：本地报告草稿，尚未上传到 GitHub，待作者审阅。

## 软件依赖

- Bash
- Python 3 和 Biopython（本次环境 Biopython 1.85）
- MAFFT（本次环境 7.526）
- R（本次环境 4.6.1），以及 `ape`（5.8.1）、`cluster`（2.1.8.2）、`ggplot2`（4.0.3）
- NCBI 网站上的 Protein BLAST（需要网络）

## 运行顺序

以下命令从项目根目录运行。R 脚本会写出分组和 silhouette 表。两张 PCoA 图需要按后面的手动步骤从 RStudio 导出。

```bash
bash scripts/prepare_data.sh
mafft --auto results/all_sequences.fasta > results/all_aligned.fasta
Rscript scripts/cluster_sequences.R
python3 scripts/predict_orfs.py
```

之后用网页 BLASTP 处理五条蛋白序列，再整理每组四条参考蛋白和一条外群蛋白。参考选择记录在 `results/reference_selection.csv`，参考蛋白保存在 `results/reference_proteins.faa`。这些文件已随项目保存；重新分析时可以照下面“人工步骤”更新。

```bash
python3 scripts/assemble_phylogeny.py
mafft --auto results/phylogeny_sequences.faa > results/phylogeny_aligned.fasta
OUTGROUP=outgroup_P0A8V2_Escherichia_coli Rscript scripts/phylogeny.R
```

## 方法和选择理由

1. **先比对，再算距离。** MAFFT 将同源位置排在一起，之后才比较碱基。R 使用课堂练习中的 JC69 距离和 PCoA，把复杂的成对距离显示在二维图上。
2. **按作业要求聚类。** 对十个 PCoA 坐标运行 k-means；用平均 silhouette 分数比较 k=2 到 k=10。脚本按课堂示例使用 `nstart=25` 和 `set.seed(123)`。取分数最高的 k=5。用组内 silhouette 最大的真实序列代表该组，避免把多个序列拼成一个不存在的“共识”序列。
3. **翻译候选蛋白。** Python 脚本按课堂 Biopython 例子检查三个正向阅读框，取最长的无终止密码子片段。脚本没有检查反向链，也没有确认完整的起止密码子，所以结果只称为候选蛋白片段。
4. **比较蛋白和参考类群。** 用 NCBI BLASTP 查找相似蛋白，并记录覆盖度、identity、E-value 和具名匹配。每组选四条有 RpoB 注释的参考蛋白，再加入大肠杆菌 K-12 RpoB 作为较远外群。
5. **建树和定根。** MAFFT 对蛋白做多序列比对；R `ape` 根据氨基酸 p-distance 构建邻接法树，并用外群定根。50 次位点重抽样用于查看分支稳定性。较高 bootstrap 值表示重抽样时该分支较常出现，不表示因果关系。

## 本次关键结果

- k=5 的平均 silhouette 最高（0.817）；k=9 次高（0.713）。五组分别有 17、17、22、22、22 条序列。
- PCoA 前两轴分别解释 64.2% 和 13.7% 的正特征值变异。
- 五条代表蛋白的 BLASTP 注释均为 DNA-directed RNA polymerase subunit beta（RpoB）。Group 2 的代表序列与具名 *Staphylococcus aureus* 命中 identity 为 99.83%，query cover 为 100%，页面显示 E-value 为 0.0。
- Group 2 只出现在 outlet_01（9 条）和 outlet_02（8 条）。这两个模拟店铺可优先复核；结果不能证明该菌致病或店铺导致病例。
- BLASTP 与参考树对个别组的属级提示不完全相同，因此报告避免把单基因结果写成精确物种鉴定。

## 人工步骤（重新复现时）

### A. 在 NCBI 运行 BLASTP

1. 打开 NCBI Protein BLAST。
2. 将 `results/representative_proteins.faa` 中五条蛋白序列粘贴到查询框。
3. 选择 BLASTP 和 ClusteredNR 数据库并运行。
4. 对每条查询查看描述、identity、query cover 和 E-value，将观察到的最佳具名命中记录到 `results/current_blastp_summary.csv`。
5. BLAST 数据库会更新；新结果可能与本次保存的摘要不同。

### B. 准备参考蛋白

1. 查看 `results/reference_selection.csv` 中每组的四个 UniProt accession，以及外群 P0A8V2。
2. 在 UniProt 按 accession 查找条目并导出 FASTA。
3. 按 CSV 中的分组顺序合并为 `results/reference_proteins.faa`，标题中保留 accession 和物种名。
4. 运行 `python3 scripts/assemble_phylogeny.py`，然后进行 MAFFT 比对和 R 建树。

### C. 从 RStudio 导出 PCoA 图

1. 在 RStudio 打开项目目录，将工作目录设为项目根目录。
2. 在 Console 输入 `source("scripts/cluster_sequences.R")`。
3. 输入 `p1` 显示按店铺着色的图，在 Plots 面板选择 **Export → Save as Image**，保存为 `results/pcoa_by_outlet.png`。
4. 输入 `p2` 显示按分组着色的图，同样导出为 `results/pcoa_by_group.png`。

## 仓库和报告状态

GitHub 项目：[charlie03149-hue/Mystery-Meat-Report-](https://github.com/charlie03149-hue/Mystery-Meat-Report-)（私有仓库）。README、课堂脚本和当前结果已同步。仓库中没有报告文件；`report/report.md` 只保存在本地，待作者确认后再决定是否提交。
