### [EM-A Stage 9 最终全同口径收口与论文数据包报告]

#### 1. 核心结论摘要
- **在线稀疏探头形变辨识与安全弃权闭环（`Run09a_Online_Probe_Compensation`）**：成功注入 EM-T `S5A` 定理（`EM-U8`），在 $32 \times 32 = 1,024$ 单元大型 2D RIS 阵面边缘仅布置 $K = 8$ 个带噪校准探头（$\sigma_{\text{probe}} = 0.02\text{ rad}$，$\operatorname{cond}(\mathbf{H}_{\text{probe}}) = 1.028$）。正常工况下后验残余形变半宽由 `0.150 rad` 压缩至 `0.02333` rad（收紧 `84.4%`），亚毫秒级（`0.087` ms）直接继承离线 `Patch-P0` 联合证书完成动态相位补偿（补偿后真实物理最坏旁瓣 `-32.13` dB）；当模拟探头发生局部遮挡异常（噪声激增至 `0.25 rad`）时，控制器在 `0.013` ms 内精准触发 `SAFE_ABSTENTION` 告警并拦截误补偿（50/50 步 100% 拦截）。
- **全同口径 `Patch-P0` 强基线对决与物理互耦交叉审计（`Run09b` & `Run09c`）**：在统一启用正 $K$ 边形内切圆收缩 $\cos(\pi/K)$、拐点拆分有损包络与主旁瓣联合认证的引擎下，重跑了 16 单元强基线对比（`EM-CGR` vs `SOCP-Round` vs `NSGA-II`）及 1,024 单元无源互耦矩阵（$\Vert\mathbf{I}_{1024}+\mathbf{C}\Vert_2 = 1.0000$）交叉审计。结果证实：异质阶梯阵列在全部测试中实现 **0% 违例（`SEPARATED`）**，而传统基线在对抗性最坏形变见证下均发生显著旁瓣超标。

#### 2. 全同口径论文核心基准总表（Unified Patch-P0 Engine）
| 实验编号与基准场景 | 阵列规模 / 预算 | 方法 / 工况 | 认证最坏 SLL 上界 (dB) | 真实物理最坏 SLL (dB) | 裁定状态 | 计算耗时 (s) |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| `Fig2_Tightness_8elem` | 8 / 16-bit | 联合认证 vs 独立放缩 | **`-14.131`** vs `-13.266` | `-14.282` | `SEPARATED` | `0.025` |
| `Fig3_Baseline_NSGA2` | 16 / 32-bit | `NSGA-II + MC (200样本)` | `N/A` (击穿) | **`-12.983` dB** (超标) | `COLLISION` | `0.563` |
| `Fig3_Baseline_SOCP` | 16 / 32-bit | `Robust SOCP + Rounding` | `N/A` (击穿) | **`-11.615` dB** (超标) | `COLLISION` | `0.019` |
| `Fig3_Ours_EMCGR` | 16 / 32-bit | **`EM-CGR` 异质阶梯** | **`-14.678` dB** | **`-14.824` dB** (达标) | **`SEPARATED`** | `0.178` |
| `Fig4_2D_64_Joint` | $8\times 8$ / 128-bit | 有损+椭球+连续立体角+互耦 | **`-14.242` dB** | **`-18.403` dB** | **`SEPARATED`** | `0.032` |
| `Fig5_2D_1024_Decomp` | $32\times 32$ / 2048-bit | 16子阵对偶+联合认证 | **`-20.021` dB** | **`-29.159` dB** | **`SEPARATED`** | `0.786` |
| `Fig6_Probe_Normal` | $32\times 32$ / 2048-bit | 8探头在线补偿 ($\sigma=0.02$) | **`-20.021` dB** | **`-32.130` dB** | **`COMPENSATED`** | `0.087` ms |
| `Fig6_Probe_Occluded` | $32\times 32$ / 2048-bit | 探头遮挡异常 ($\sigma=0.25$) | `SAFE_ABSTENTION` | 保持基准 (`-34.860` dB) | **`ABSTAINED`** | `0.013` ms |

#### 3. 论文高清矢量图数据包清单（`outputs_final_paper/paper_plot_data/`）
| CSV / JSON 文件名 | 大小 (B) | SHA-256 校验码 | 对应论文插图 |
| :--- | :---: | :--- | :--- |
| `fig1_doa_gain_pareto.csv` | `397` | `6517117d4264b08b4edae45edbc3076506bfa665b16b9cd1c0142f725157f76a` | Fig. 1: 主瓣增益维持率 vs DOA 测向分辨率帕累托前沿 |
| `fig2_phase_transition_sweep.csv` | `1687` | `2dfa9947d4c194d600c631ab77bd3b2272f4fb8a5e3006c05123d731dcce6e1f` | Fig. 2: 高频强形变下 1-bit 占比跳跃相变曲线 ($\delta_{\text{crit}}=0.2568$) |
| `fig3_adversarial_baselines.csv` | `6891` | `bc28b14f8d1f6c55a072b10223177dccad85eb0bf5b4cc407efd8d6d52917611` | Fig. 3: EM-CGR vs SOCP-Round vs NSGA-II 对抗形变方向图对比 |
| `fig4_tightness_and_scaling.csv` | `412` | `545b7367b5f25edc00237afed742bb453782c37fedea74eb205c6b8eb650150a` | Fig. 4: 8 单元紧致度间隙（0.15 dB）与 16–1024 单元分块对偶加速曲线 |
| `fig5_online_probe_trajectory.csv` | `19297` | `5871bfc35792a7db61b0554c457b5b03910c2c4455f51d72d93ef5a6a5d173eb` | Fig. 5: 200 步在轨热冲击下的后验形变收缩与安全弃权轨迹 |
| `FINAL_PROJECT_MANIFEST.json` | `3579` | `2cfceb95709f19419bbf5c0da12cae4589d4b845ae758de05d011f73c433236c` | 全库 Stage 1 至 Patch-P0 全部 SHA-256 校验码总目录 |

#### 4. 全库独立有理数验证器（verify_em.py）最终总审计结果
- Stage 9 审计总耗时：`3.111` s，核验在线后验收缩区间（`EM-U8`）与统一联合认证证书（`Run09b`）共 `609` 项（含 `129` 组零和对偶），在线后验最大复核偏差 `7.63e-17`，最终审计结论：**`ALL PASS`**。
- 全项目历史冻结产物目录完整性（Stage 1 ~ Patch-P0）：**`ALL INTACT`**。
