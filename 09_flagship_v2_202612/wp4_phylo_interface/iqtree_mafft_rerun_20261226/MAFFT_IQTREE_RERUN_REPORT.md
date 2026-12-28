# CHG-0044 · WP4.1 建树/ASR 标准工具重跑报告（MAFFT 7.526 + IQ-TREE 2.4.0）

- **日期**：2026-12-27（UTC 2026-12-26 晚）
- **动机**：原 WP4.1（`CHG-0011`）因本机无 `mafft`/`iqtree2`，采用自写精确 F81-AA Felsenstein 剪枝 ML + L-BFGS-B 分支优化 + 边际经验贝叶斯 ASR + NJ site bootstrap；本次按标准工具链重跑同一输入，不改冻结产物。
- **输入（只读冻结，未改）**：`analysis/flagship_v2_20261219/wp4_phylo_interface/wp4_1_6sp_vp24_251aa.fasta`（6 物种 × 251 aa，无缺口；SHA-256 `432faef2d9d075a8…`）、`wp4_1_results.json`、`wp4_1_marginal_asr_focal_sites.tsv`。
- **输出（隔离新目录）**：本目录 `analysis/flagship_v2_20261219/wp4_phylo_interface/iqtree_mafft_rerun_20261226/`。
- **工具**：MAFFT `v7.526 (2024/Apr/26)` Windows 版（`tools/mafft-7.526-win64-signed.zip`，SHA-256 `7c3a508c8512af04…`）；IQ-TREE `2.4.0`（`<LOCAL_USER_DIR> `20261220`。

## 1. MAFFT（多序列比对）

- 命令：`MAFFT v7.526` 的 `--auto`（自动选择 **L-INS-i**；`mafft/mafft_strategy.txt`）。
- 结果：**6 条序列 × 251 列，0 缺口**；逐序列与冻结比对**完全一致**（`mafft_alignment_identical_to_frozen = true`）。
- 说明：6 条 VP24 本就无 indel，MAFFT 的作用是提供标准工具链来源，不引入新比对差异。

## 2. IQ-TREE 2.4.0（ML 树 + UFBoot 1000）

| 运行 | 模型 | log-likelihood | UFBoot 1000 支持度（3 个无根分裂） | 与旧 T1 的 RF |
|---|---|---|---|---|
| 主分析（ModelFinder `-m MFP`） | **Q.plant+G4**（BIC 最优） | **−1590.6812** | (BDBV,TAFV) **100**；(BDBV,EBOV,TAFV) **95**；(RESTV,SUDV) **79** | **0**（3/3 分裂共享） |
| 敏感性（预设 `-m LG+G4`） | LG+G4 | **−1600.3598** | (BDBV,TAFV) **100**；(BDBV,EBOV,TAFV) **93**；(RESTV,SUDV) **78** | **0**（3/3 分裂共享） |

- 新树与旧自写 T1（`((BDBV,TAFV),EBOV),((SUDV,RESTV),BOMV)`）**拓扑完全一致**（`bio_phylo_compare` 风格 RF 距离 = 0，3/3 分裂共享）。
- 注：旧数字为 F81-AA 自写 ML（LL −1756.414），两套模型/算法不可逐位比较；旧自助法为 **NJ site bootstrap**（非 UFBoot），数值不可互换。
- **模型选择弱**：6 taxa × 251 aa 下 ModelFinder 的 BIC 选型不稳；因此同时给出预设 LG+G4 敏感性，两者结论一致。

### 2.1 候选拓扑比较（同一模型下固定拓扑评估 T1–T5）

| 模型 | T1 | T2 | T3 | T4 | T5 |
|---|---|---|---|---|---|
| Q.plant+G4：ΔAIC（相对 T1） | **0** | 12.63 | 12.00 | 55.32 | 55.33 |
| LG+G4：ΔAIC（相对 T1） | **0** | 13.79 | 11.39 | 52.92 | 52.92 |

T1 在两种模型下均最优；旧 F81-AA 报告的 ΔAIC(T3)=22.7 在新模型下变为 12.0 / 11.39（量级不变，数值不同，正文不得直接沿用旧 ΔAIC）。

## 3. ASR（IQ-TREE `--ancestral`，经验贝叶斯边际后验）

固定 T1 拓扑并标注内部节点（`N_BT` = BDBV+TAFV 祖先；`N_BTE` = BDBV+TAFV+EBOV 祖先；`N_SR`、`N_SRB` 为 SUDV/RESTV/BOMV 侧）后，提取 5 个焦点位点的 MAP 后验；与旧自写经验贝叶斯 ASR（`wp4_1_marginal_asr_focal_sites.tsv`）对比。

### 3.1 两步起源关键节点（MFP 主模型 / LG+G4 敏感性 vs 旧 F81-AA）

**N_BTE（BDBV+TAFV+EBOV 祖先）**

| 位点 | 旧 MAP(P) | 新 MFP MAP(P) | 新 LG+G4 MAP(P) |
|---|---|---|---|
| 83 | P (1.000) | P (1.000) | P (1.000) |
| 135 | N (0.999) | N (0.998) | N (0.998) |
| 140 | R (0.800) | R (0.906) | R (0.806) |
| 141 | V (0.999) | V (0.993) | V (0.996) |
| 184 | Q (0.626) | Q (0.619) | Q (0.731) |

**N_BT（BDBV+TAFV 茎枝祖先）**

| 位点 | 旧 MAP(P) | 新 MFP MAP(P) | 新 LG+G4 MAP(P) |
|---|---|---|---|
| 83 | P (0.998) | P (0.992) | P (0.995) |
| 135 | Q (0.997) | Q (0.994) | Q (0.994) |
| 140 | Q (0.452) | Q (0.477) | Q (0.540) |
| 141 | A (0.996) | A (0.985) | A (0.987) |
| 184 | K (0.479) | K (0.555) | K (0.584) |

- **MAP 一致率**：MFP 主模型 **19/20**、LG+G4 **20/20**（4 节点 × 5 位点）。唯一不一致：`N_SRB` 184 位（旧 Q 0.362；新 MFP N 0.349；LG+G4 Q 0.342）——该节点不在两步起源主张范围内，且该位点本身低于分辨力（MAP 概率均 ~0.35）。
- **两步起源结论保持**：N_BTE = P83/N135/R140/V141/Q184；N_BT = P83/**Q135**/**A141**（P>0.98）；BDBV 末端 = S83/Q135/H140/A141/R184 → 即 N135Q 与 V141A 在 BDBV+Tai Forest 茎枝，P83S/H140/R184 在 BDBV 末端，**两种模型下同一结论**。
- 说明：IQ-TREE 的无根树没有旧实现里任取根位点的 `R` 节点后验（根状态在无根模型不可识别），旧 `R` 列不进入比较。

## 4. 结论与边界

1. 用 MAFFT 7.526 + IQ-TREE 2.4.0（MFP 模型 + UFBoot 1000 + `--ancestral`）在同一条 6×251 aa 比对上重跑：**拓扑与旧 T1 完全一致（RF=0）**，**两步起源的 ASR 结论逐条保持**（19/20 与 20/20 MAP 一致）。
2. 数值变化（不得沿用旧值，用新值）：LL 从 −1756.414（F81-AA）变为 −1590.6812（Q.plant+G4）/ −1600.3598（LG+G4）；ΔAIC(T3) 从 22.7 变为 12.00（Q.plant+G4）/ 11.39（LG+G4）；UFBoot 支持度 (RESTV,SUDV)=79/78 等。
3. 本次仅新增本目录文件，**未改冻结 `wp4_1_results.json`/旧报告/稿件**；是否把 WP4.1 文字中的数字与工具表述改成新版，留待下一决策（需另记 CHG 并改稿）。
4. 验证：`verify_rerun_wp4_1.py` → **26/26 PASS**（`VERIFY_RERUN_WP4_1.json`）。

## 5. 输出文件

- `rerun_wp4_1_iqtree_mafft.py`（主脚本，可重跑）
- `verify_rerun_wp4_1.py`、`VERIFY_RERUN_WP4_1.json`（独立验证）
- `wp4_1_rerun_results.json`（机读结果）
- `asr_focal_comparison.tsv`（40 行：2 模型 × 4 节点 × 5 位点）
- `mafft/`（raw/aligned FASTA、version、strategy、stderr log）
- `iqtree/mfp/`、`iqtree/mfp_asr/`、`iqtree/lg_g4/`、`iqtree/lg_g4_asr/`、`iqtree/topo_eval/`（IQ-TREE 全部输入输出）
- `tools/mafft-7.526-win64-signed.zip`（含解压 `tools/mafft-win/`）

## 6. 复现命令

```powershell
python analysis\flagship_v2_20261219\wp4_phylo_interface\iqtree_mafft_rerun_20261226\rerun_wp4_1_iqtree_mafft.py
python analysis\flagship_v2_20261219\wp4_phylo_interface\iqtree_mafft_rerun_20261226\verify_rerun_wp4_1.py
python _coord\round_FLAGSHIP_UPGRADE_20261219\log_change.py --verify
```
