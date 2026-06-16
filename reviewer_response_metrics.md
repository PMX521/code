# Reviewer response — Risk Only model (figure 4.pdf, AUC 0.942)

Use these values for **Comment #5** (confidence intervals).  
Model: **Risk Only** (microbiome risk score only), **training set**, n = 116.

## Performance table

| Metric | Point estimate | 95% CI |
|--------|----------------|--------|
| AUC | 0.943 | 0.906 – 0.980 |
| Sensitivity | 0.937 | 0.875 – 0.986 |
| Specificity | 0.811 | 0.700 – 0.914 |
| Optimal threshold | 0.698 | — |

- Manuscript figure **4.pdf** reports **AUC = 0.942** (rounded); recomputed AUC = **0.943** (DeLong CI as above).
- AUC CI: DeLong method (`pROC::ci.auc`).
- Sensitivity / specificity CI: bootstrap (1000 replicates) at Youden-optimal threshold.

## English snippet (paste into response letter)

> We have added 95% confidence intervals for the Risk Only prediction model shown in Figure 4 (training set, n = 116). The area under the ROC curve was 0.943 (95% CI: 0.906–0.980). At the Youden-optimal threshold (0.698), sensitivity was 0.937 (95% CI: 0.875–0.986) and specificity was 0.811 (95% CI: 0.700–0.914). AUC confidence intervals were estimated using DeLong’s method; sensitivity and specificity intervals were obtained by bootstrap resampling (1,000 iterations).

## 中文片段（修回说明用）

> 我们已补充图4所示 Risk Only 模型（训练集，n=116）的性能指标 95% 置信区间：AUC 为 0.943（95% CI：0.906–0.980）；在 Youden 最佳阈值 0.698 下，灵敏度为 0.937（95% CI：0.875–0.986），特异度为 0.811（95% CI：0.700–0.914）。AUC 的置信区间采用 DeLong 法估计；灵敏度与特异度采用 Bootstrap 法（1000 次重抽样）估计。

## Reproduce

```r
setwd("path/to/GitHub_Repo")
source("scripts/calculate_risk_only_model_CI.R")
source("scripts/plot_final_models.R")
```

Outputs: `results/risk_only_train_performance.txt`, `results/ROC_risk_only_train.pdf`
