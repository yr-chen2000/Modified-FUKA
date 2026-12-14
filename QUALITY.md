# 双倾斜 BHNS 的检验结果

## Virial error

取 $\delta_{\rm vir}=(M_{\rm ADM}-M_{\rm K})/M_{\rm ADM}$，报告误差大小时取绝对值。$M_{\rm K}$ 取自惯性时间归一的 lapse。在共形平坦、渐近平直的外域，谱面积分给出 $M_{\rm ADM}=-(2\pi)^{-1}\oint_\infty\partial_r\psi\,dS$ 和 $M_{\rm K}=(4\pi)^{-1}\oint_\infty\partial_r\alpha\,dS$。第二种提取直接对谱场关于 $u=1/r$ 在 $u=0$ 求导，以 32 个 Gauss 点和 64 个方位角对 $2\partial_u\psi$ 和 $-\partial_u\alpha$ 求球面平均。每行记录同一份切片上的两种测量。

| 双倾斜算例 | $M_{\rm ADM}$ | $M_{\rm K}$ | 面积分 $\delta_{\rm vir}$ | $1/r$ 系数 $\delta_{\rm vir}$ |
|---|---:|---:|---:|---:|
| [主参数 N=11](validation/virial-mass-N11.log) | 5.35030539504 | 5.34995898798 | +6.47453e−5 | +6.26196e−5 |
| [主参数 N=15](validation/virial-mass-N15.log) | 5.35048474473 | 5.35084880687 | −6.80428e−5 | −6.80423e−5 |
| [较大自旋 N=11](validation/virial-moderate-N11.log) | 5.46835914977 | 5.46839185273 | −5.98040e−6 | −8.11998e−6 |

主算例 N=15 的两种提取相差 $4.86\times10^{-10}$。从 N=11 到 N=15，符号翻转，绝对值略增。这两点支持报告当前失配的量级，无法确定其连续极限或收敛阶。较大自旋 N=11 对提取方法更敏感，二者相差 $2.14\times10^{-6}$。轨道角速度通过星心力平衡求出，ADM 与 Komar 质量之差作为单独的全局准平衡诊断保留。

## 局部场与质量

主算例种子取坐标间距 40、孤立 NS 引力质量 1.35、BH 质量 4.05。目标自旋为 $\chi_{\rm NS}=(0.015,0.006,0.015)$，$\chi_{\rm BH}=(-0.025,0.005,0.054)$。较大自旋算例取 $(0.06,0.03,0.07)$ 和 $(-0.20,0.06,0.20)$。两组都固定 BH 切除尺度，主算例 N=15 最终视界 Christodoulou 质量为 4.05470425，较大自旋 N=11 为 4.17371716。

| 主算例 N=15 | 独立检验或存盘读回值 |
|---|---:|
| 无穷远 2048 个方向最大 $\lvert\psi-1\rvert,\lvert\alpha-1\rvert,\lVert\beta_{\rm inertial}\rVert$ | 6.66e−16，8.88e−16，3.11e−18 |
| 最大 $\lvert P^i_{\rm ADM}\rvert$ | 1.2e−13 |
| NS 重子质量目标、加密求积控制值 | 1.48437446237，1.48437446119 |
| 从原生变形星壳及独立笛卡尔场积分的重子质量 | 1.48437408342，1.48437369305 |
| 奇、偶方程残差最大值 | 3.73e−9，2.99e−10 |
| 160 个非配点 Hamiltonian、动量约束 RMS | 2.27e−5，3.50e−5 |
| 视界外向膨胀最大值、星面共转流速法向分量最大值 | 3.69e−8，1.11e−5 |

最外紧致化域从坐标半径 80 延伸至无穷远。无穷远惯性 shift 的 $1/r$ 系数最大范数在主算例 N=11 为 0.0118，N=15 为 0.000753。共转速度场中的轨道旋转另行加入。可在归档中查看视界、星面、质量积分原始日志。[无穷远](validation/virial-mass-N15.log) · [N=15 完整数据](examples/mass-N15.tar.gz) · [重新编译后读回](validation/standalone-N15.log)

星壳是这组数据中局部约束最敏感的区域。在 48 条射线的实际星面半径的 96% 处，Hamiltonian 残差 RMS 为 $1.58\times10^{-4}$。除以拉普拉斯项、外曲率项和物质项各自的 RMS 之和，得 98.6%。若将拉普拉斯内三个方向的二阶导数分别计入分母，得到 1.62%。两者反映了这一层中二阶导数的相消。用前一种定义，在参考半径 5.9 的 62% 处为 0.0772%。[径向采样与两种归一](validation/constraints_terms_N15.log)

流体势的连续性方程从实际 $\rho(H)$ 插值求导，$H=\ln h$。归档仍保留 SFHo 原表的压力。若单调冷物态满足 $dp=\rho\,dh$，相邻节点须满足 $\Delta p/\rho_{i+1}\le\Delta h\le\Delta p/\rho_i$。原表在 $0.001<H<0.020$ 的 111 个单调区间中有 14 个越界。在质量 1.35 的孤立 TOV 对照中，按原表 $p(e)$ 和按焓积分得到的半径相差约 7.8 米。[原表节点](validation/raw_nodes.log) · [压力形式 TOV](validation/tov_compare.log) · [焓形式 TOV](validation/tov_native.log)

这些检验支持用本组 ID 做试演化。偏心率、初始恒星振荡和真实自旋进动仍需用时域演化测量。准平衡自旋流的物理依据和不同方法的对照见相关原始论文。[Tichy](https://arxiv.org/abs/1107.1440) · [Tacik、Foucart、Pfeiffer 等](https://arxiv.org/abs/1607.07962) · [Rashti 等](https://arxiv.org/abs/2109.14511)

## 独立构建复算

从本目录编译全部库源码后，用随包对齐种子和 160 个 MPI 进程重新求解主参数 N=11。与原存盘结果比较，六个自旋分量最大差为 $2.1\times10^{-13}$，有符号 virial error 的差为 $9.98\times10^{-11}$。解析回归中的笛卡尔梯度及奇偶代数最大误差为 $4.92\times10^{-13}$ 以内。[解析回归](validation/standalone-ctest.log) · [完整求解](validation/reproduced-N11.log) · [逐量比较](validation/reproduction-check.log)
