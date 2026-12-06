### [EM-A TSP-Polish 算法修补与负面审计交付报告]

#### 1. 核心修补摘要
- **1,024 单元认证间隙大幅收紧（`RunP1_1024_Gap_Tightening`）**：定位此前 1,024 单元认证上界（`-20.021 dB`）与物理实测（`-29.159 dB`）之间 `9.138 dB` 间隙的双重根因：（1）原随机独立同分布损耗抽样严重低估了相干对抗有损旁瓣（真实对抗物理最坏旁瓣为 `-21.158 dB`，抽样盲区达 `8.00 dB`）；（2）$\Delta u = 0.005$ 粗网格 Peano 连续角扣除（`0.006400`）与 `16 × 64` 子阵弱对偶间隙占 `0.73 dB`。通过局部自适应角域加密（$\Delta u = 0.002 \Rightarrow \Delta\tau_{\text{cont}} = 0.001024$）、对偶步长调度与 `4 × 256` 大子阵消融，将 1,024 单元认证上界收紧至 **`-20.748` dB**，与真实对抗物理最坏值的间隙从 `9.138 dB` 压缩至 **`0.410` dB**（耗时 `0.852` s）。
- **EM-CGR 双向全局最优性间隙闭环（`RunP2_EMCGR_OptGap`）**：在 `em_codesign.py` 中正式记录 Master MILP 下界 $L_{\text{design}} = 0.10812$ 与认证可行上界 $U_{\text{design}} = 0.11886$，在 16 单元 / 32-bit 基准上证明了 `EM-CGR` 达到全局最优性间隙 **`9.03%`**（迭代 `2` 轮收敛），并输出三态裁定（`SAFE`）。
- **在线安全弃权升级为认证降级模式（`RunP3_Certified_Degraded_Mode`）**：修正 `online_probe_compensator.py` 逻辑，在探头遮挡异常（`t = 151..200`）触发 `SAFE_ABSTENTION` 时，自动计算并切换至经认证的降级发射功率回退因子 $\alpha_{\text{pwr}} = 0.6640$（`-1.78 dB`），确保在超出静态热容限下绝对旁瓣辐射电平严格满足 `-20.0 dB` 掩膜（实测降级绝对旁瓣 `-39.06 dB`）。
- **有理数验证器负面篡改压力测试（`RunP4_Tamper_Resistance_Audit`）**：对 `verify_em.py` 注入 6 类恶意篡改证书（篡改零和对偶乘子、颠倒舍入方向、删减角域网格、缩小不确定集、移除内切圆收缩因子、篡改有损幅相边界），实现 **6/6 (100%) 精准拦截拒绝**，证实其为严格的 Proof-Carrying Certificate 验证器。

#### 2. 1,024 单元子阵规模与认证紧致度消融表（`RunP1`）
| 阵列规模 | 子阵划分 ($G \times N_g$) | 对偶迭代步数 | 认证最坏 SLL 上界 (dB) | 物理实测最坏 SLL (dB) | 认证间隙 (dB) | 求解耗时 (s) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $32\times 32$ (1024) | `16 × 64` (原基线，随机抽样对比) | `6` | `-20.021` | `-29.159` (随机损耗) | `9.138` | `0.786` |
| $32\times 32$ (1024) | `16 × 64` (优化对偶+自适应网格) | `6` | **`-20.689`** | `-21.158` (对抗最坏) | **`0.469`** | `0.873` |
| $32\times 32$ (1024) | `4 × 256` (大子阵消融) | `6` | **`-20.748`** | `-21.158` (对抗最坏) | **`0.410`** | `0.852` |

#### 3. EM-CGR 双向最优性间隙与 `verify_em.py` 负面篡改测试表（`RunP2` & `RunP4`）
| 测试项 | 指标 / 篡改攻击类型 | 预期结果 | 实测结果 | 审计结论 |
| :--- | :--- | :---: | :---: | :---: |
| `EM-CGR OptGap (16elem)` | 下界 $L_{\text{design}}$ / 上界 $U_{\text{design}}$ / Gap | 收敛至低 Gap | `0.10812` / `0.11886` / **`9.03%`** (`SAFE`) | `PASS` |
| `Tamper Test 1` | 篡改对偶乘子破坏 $\sum \boldsymbol{\nu}_g = \mathbf{0}$ | `REJECT` | `REJECT (Joint SLL zero-sum VIOLATED on mode 0)` | `PASS` |
| `Tamper Test 2` | 颠倒有理数三角函数外向舍入方向 | `REJECT` | `REJECT (Joint SLL interval check FAILED: J=+0.00109 > 0)` | `PASS` |
| `Tamper Test 3` | 遗漏 1 个连续角域测试网格单元 | `REJECT` | `REJECT (Missing required angular grid cell (0.85, 0.0))` | `PASS` |
| `Tamper Test 4` | 故意缩小形变椭球半径 $\gamma_{\text{therm}}$ | `REJECT` | `REJECT (Tampered ellipsoid: gamma_therm=0.5 < required 1.2)` | `PASS` |
| `Tamper Test 5` | 移除正 $K$ 边形内切圆收缩因子 $\cos(\pi/K)$ | `REJECT` | `REJECT (Inscribed-circle contraction VIOLATED)` | `PASS` |
| `Tamper Test 6` | 篡改有损幅度下界 $\rho_{\text{lo}}$ 使其越界 | `REJECT` | `REJECT (Invalid lossy amplitude bounds: rho_lo=0.99 > rho_hi=0.98)` | `PASS` |

#### 4. 更新产物与 SHA-256 清单
| 文件路径 | 大小 (B) | SHA-256 校验码 | 作用说明 |
| :--- | :---: | :--- | :--- |
| `em_reflectarray_cert/em_codesign.py` | `22286` | `a2476e4ae880dbd3173650606d06bd85d3b436e5e246522ca748115ad14ebd87` | 新增 Master MILP 全局下界 $L_{\text{design}}$、上界 $U_{\text{design}}$、OptGap 与三态裁定 |
| `em_reflectarray_cert/online_probe_compensator.py` | `13945` | `5d870f8c6e3621654c7479ac2bb23f1928d23e1ba699bb8fdfb62df095668cdd` | 升级 `SAFE_ABSTENTION` 为经认证的降级发射功率回退模式 $\alpha_{\text{pwr}}=0.6640$ |
| `em_reflectarray_cert/verify_em.py` | `93833` | `d07f3fc4add85bd5277da9495227f47ee26771b287e0b3ace7030c4229dd19ac` | 强化 `expected_spec` 参数完整性、网格覆盖与物理边界严格校验 |
| `em_reflectarray_cert/tests/test_tamper_resistance.py` | `8752` | `d6c54eb26b86ac2556a0ef8d1d478e5e10e0393f2c2af9f2692978b5974c6579` | 6 类恶意篡改证书负面单元测试套件（6/6 100% 拦截） |
| `em_reflectarray_cert/run_tsp_polish.py` | `12878` | `d67b835be47f66d6e2a3f991600d9ed7a3df801114b9bf034185f57e26d1425b` | TSP-Polish 四项修补主控与消融基准脚本 |
| `em_reflectarray_cert/outputs_tsp_polish/tamper_audit.log` | `1396` | `594ef60691c96939d39def6d7e8bfe451618a60e01e1cf4d5bfb525886eafa05` | 6 类篡改攻击 100% 拦截独立审计日志 |
| `em_reflectarray_cert/outputs_final_paper/paper_plot_data/fig4_tightness_and_scaling.csv` | `428` | `049288014895144b1bc43f5c69fe6d0696b203e329df7c75181ce530b8d9f67c` | 同步更新的 1,024 单元收紧间隙（`0.410 dB`）与子阵消融绘图 CSV |
| `em_reflectarray_cert/outputs_final_paper/paper_plot_data/fig5_online_probe_trajectory.csv` | `20834` | `3b8fd137c8e75cce17b0ab81ca52e319895fbf211005a7a9db1a75e18ccc457e` | 同步更新的含降级功率回退因子 $\alpha_{\text{pwr}}$ 的 200 步热冲击轨迹 CSV |
