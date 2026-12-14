# Modified-FUKA · 官方与倾斜 BHNS 初值代码对照

[中文逐文件修改说明（PDF）](docs/FUKA-test_tilted-review-zh.pdf) · [逐行比较（目录已对齐）](https://github.com/yr-chen2000/Modified-FUKA/compare/fuka-layout...test-tilted) · [完整目录比较](https://github.com/yr-chen2000/Modified-FUKA/compare/fuka-standard...test-tilted)

| 分支 | 内容 |
| --- | --- |
| [fuka-standard](https://github.com/yr-chen2000/Modified-FUKA/tree/fuka-standard) | FUKA-ID/fuka 官方提交 928df51，含原始 Git 历史 |
| [test-tilted](https://github.com/yr-chen2000/Modified-FUKA/tree/test-tilted) | Sakura 的 test_tilted 源码、EOS、分发示例和验证脚本 |
| [fuka-layout](https://github.com/yr-chen2000/Modified-FUKA/tree/fuka-layout) | 供审阅的中间版本，把能定位的官方文件映射到两套库的实际位置 |
| main | 修改版源码、此导航和中文 PDF |

PDF 按物理方程、计算域及边界、谱基、其他实现列出改动。原项目 README 引用的历史作业日志、研究笔记和构建产物保存在 Sakura。

---

# test_tilted · 从孤立体开始的全空间倾斜 BHNS 初值

## 用一个双星配置从头运行

在 Sakura 执行以下命令。例子的距离为 40，EOS 为 SFHo 冷表，中子星孤立 ADM 质量为 1.35，黑洞质量参数为 4.05，两个孤立体取 N9，双星取 N11。EOS 表随代码放在 `eos/SFHosekig.lorene`。用户只需提供物理参数文件和 EOS，不需要任何输入谱场或检查点。

```bash
cd /sakura/ptmp/yche/test_tilted
cp examples/cold-N11.info my-bhns.info
# 可编辑 my-bhns.info 的质量、距离、EOS、分辨率和 tilted 段。
sbatch run_cold.sbatch my-bhns.info my-bhns-run
```

从本版本根目录提交。第二个参数指定新目录；已存在的目录会保留且此次调用退出。默认用 4 节点、每节点 40 个 MPI 进程。作业自行加载环境；在已有资源分配中也可以从 Bash 执行 `./run_cold.sbatch my-bhns.info my-bhns-run`。批处理脚本本身只启动一次，各计算阶段由它内部的 `srun` 并行启动。

| 在输入中编辑 | 含义 |
|---|---|
| `binary.distance`、`ns1.madm`、`bh2.mch`（后两项在 `binary` 下） | 坐标间距与质量；采用几何单位。Stable 用输入质量和间距计算初始质心、轨道频率及外区尺度。 |
| `binary.ns1.eosfile` | 指定冷表。相对路径从输入文件所在目录解析；单独的文件名也会在输入旁的 `eos/` 和项目的 `eos/` 查找。也可给出绝对路径。所用表复制进算例，供两个阶段共同读取。 |
| `binary.ns1.res`、`binary.bh2.res` | 两个镜面对称孤立解各自的目标分辨率。Stable 从 9 起，按 2 增加。 |
| `binary.res` | 叠加初猜的径向分辨率，也是 Test4 全空间双星的径向分辨率。 |
| `binary.ns1.chi`、`binary.bh2.chi` | 冷启动会在工作副本中将这两项设为相应的 `tilted.*.chi`。Stable 用这些模长求沿 +z 自旋的孤立体。 |
| `tilted.ns`、`tilted.bh` | 最终双星的目标自旋。每项填无量纲模长 `chi`、相对坐标 +z 轴的 `theta_deg`、从 +x 朝 +y 量起的 `phi_deg`。由 Test4 将目标转换成笛卡尔分量并求解六个自旋约束。 |
| `tilted.binary_excision_radius`（可选） | 双星固定视界的坐标半径，采用代码长度单位。省略时取本次孤立 BH 的视界半径。复现同一固定内边界时可显式给值。 |
| `tilted.vertical_balance`、`tilted.volume_mass` | 传给原 Test4 的垂直力平衡和重子质量积分选项，例子均为 `on`。 |

**计算顺序**

1. Stable 从质量、EOS 和正的目标自旋模长求解赤道对称的孤立 NS、BH，并按 `use_boosted_co` 生成各自带轨道运动的版本。在运行目录的 `COs/` 保存孤立谱解。
2. 生成 `initbin.info/.dat` 来确定双星的谱域和中心。在全空间逐点把坐标减去各自的中心，反向旋转到孤立体坐标，读取标量和矢量场，再正向旋转矢量分量。星面也随孤立物质旋转。带轨道运动的解与静止解之差在原轨道坐标下叠加，保留原坐标系的轨道运动。
3. 保存实际进入双星迭代的 `rotated-init.id/`。首次双星残差之前，从 shift 的笛卡尔差分和球面积分独立测量两颗天体的自旋，记在 `fixed-profile.log` 的 `INITIAL_SPINS_BEFORE_FIRST_BINARY_RESIDUAL` 段。随后按 Test4 固定星面方程求解，生成 `fixed-profile.id/`。
4. 将固定星面解交给自由星面求解器，生成 `data.id/`。重新打开这份归档并执行 Test4 的全空间检查，见 `check.log`。两阶段均须达到离散残差门槛。

**质量和几何。** 在双星输入中明确给出正的 `binary.ns1.mb` 时，冷启动使用该重子质量作为双星目标。未给出时沿用原自动选择，对零自旋取相应 TOV 值，对有自旋取孤立 NS 的重子质量。孤立引力质量由 `binary.ns1.madm` 指定。双星求解器固定 BH 切除面的坐标半径，最终视界质量用面积和读回的自旋测量。

**输入与输出。** `request.info` 保存原始配置，`cold.info` 是 Stable 的工作配置，`isolated.sources` 记录本次实际读取的孤立体文件及 NS 坐标缩放。`seed.args` 与 `tilted.args` 记录全空间入口选项。固定星面和自由星面日志分别为 `fixed-profile.log`、`tilted.log`。

**实现与重建**

`stable_seed/include` 和 `stable_seed/src` 来自 `/sakura/ptmp/yogao/share/FUKA_stable`，原件校验见 `stable_seed/STABLE_SHA256SUMS`。`stable_seed/make_initbin_bhns.cpp` 基于同一版本的 `codes/BNS_dev/src/make_initbin_bhns.cpp`。它在独立进程中链接私有 Stable 库。Test4 进程使用自己的全空间库，新增入口可以把本次生成的固定星面归档交给自由表面求解。两套既有阶段的残差方程、目标自旋约束和容差沿用 Test4。完整构建及原解析回归可在版本根目录运行 `sbatch build-validation.sbatch`，逐条命令见下方“编译与回归”。

## 先旋转孤立场的 N11 验证

同一套 SFHo、质量、间距与倾斜自旋使用两种视界几何。默认算例见 `validation/rotation-20261127/cold-N11`。以旧 Test4 的固定视界半径为显式几何输入的配置是 `examples/cold-N11-same-excision.info`。两者各自在新的运行目录求解孤立体。定量结果见 `validation/rotation-20261127/RESULT_zh.md`。

## 历史验证：先用零自旋孤立体叠加的 N11 算例

Sakura 作业 `357310` 使用 `examples/cold-N11.info`，4 节点、160 个 MPI 进程。所有阶段退出码均为 0，总墙钟为 10 分 52 秒。用户输入的校验值与运行目录中的 `request.info` 相同，两阶段使用同一份 SFHo 表。作业 `357315` 用最终源码重建可执行程序，通过原 Test4 的解析回归，再用 8 个 MPI 进程读回同一结果，得到相同的最大离散方程残差。

| 阶段 | 墙钟 | 实际结果 |
|---|---:|---|
| 赤道对称孤立 NS 与 BH，生成 N11 双星初猜 | 48 秒 | 两个 N9 孤立体及其 boost 解均写入本算例的 `COs/` |
| 全空间，固定星面 | 3 分 50 秒 | 146725 个未知量，残差由 0.886526 降到 1.139×10⁻¹¹ |
| 全空间，自由星面 | 5 分 55 秒 | 195631 个未知量，残差由 4.958×10⁻³ 降到 1.331×10⁻¹¹ |
| 从 `data.id/` 重新读回 | 16 秒 | 重算最大离散方程残差为 1.331×10⁻¹¹，加密体积分的 NS 重子质量与目标之差为 −3.489×10⁻⁹ |

NS 目标自旋分量为 `(0.015, 0.006, 0.015)`，BH 为 `(-0.025, 0.005, 0.054)`。独立差分得到的 NS 极角为 47.12391°，目标为 47.12401°。BH 的独立差分极角为 25.27346890°，目标为 25.27346888°。网格外 160 点、差分间距 0.0075 的检验中，Hamiltonian 约束 RMS 为 2.11×10⁻⁵，共形动量约束 RMS 为 3.69×10⁻⁵。离散方程的收敛容差和这些网格外误差衡量不同的量。

孤立 BH 的输入质量是 4.05。Test4 的双星阶段固定切除面的坐标位置，按目标约束三个自旋分量。最终视界测得的不可约质量为 4.20157490，由视界面积和实测自旋推算的 Christodoulou 质量为 4.20345068，比孤立输入高约 3.79%。如需使用指定终态质量，应以双星视界测量为准。

[最终归档](validation/fullspace-cold-N11/data.id/) · [全空间求解日志](validation/fullspace-cold-N11/tilted.log) · [归档读回及网格外检查](validation/fullspace-cold-N11/check.log)

先前作业 `357246` 从相同物理参数的叠加初猜直接进入自由星面，在残差约 0.77436 处反复回退并超时。因此，示例冷启动先执行固定星面阶段。原有的已对齐双星种子入口仍可直接使用。

---

## 继承的 Test4 求解器及原有种子入口

Test4 基于 Sakura 上 yogao 共享的 `/sakura/ptmp/yogao/share/tilted_bhns`。它从同一份对齐的 BHNS 种子出发，求解相同的 XCTS、流体势、焓和自由星面方程。单位为 $G=c=M_\odot=1$。

球形域覆盖 $0\leq\theta\leq\pi$，保持种子原有的方位分辨率。双球域围绕两星连线的方位角覆盖 $[0,2\pi)$。径向分辨率为 $N$ 时，球形域配点数为 $N\times(2N-1)\times(N-1)$，双球域为 $N\times N\times 2(N-1)$。球形域保留极轴正则条件，并去掉在全极角配点上缺少独立正弦配对的最高极角模式。每个物理场和每个笛卡尔分量在全域各存一份谱展开。半域种子只在读入时按自身谱基延拓，随后南、北半球的未知量由同一组全域残差求解。空间划分、切除半径、EOS、自由面坐标变换、质量控制和轨道平衡沿用 yogao 的模型。全域谱基与正则性处理移植自本机的 `FUKA_test3/include/Solvers/tbhns_xcts`。

## 指定实际自旋

使用 `--chi-angles` 时，分别给 NS 和 BH 指定无量纲自旋模长、极角 $\theta$ 和方位角 $\phi$。参数顺序为 `NS_mag NS_theta_deg NS_phi_deg BH_mag BH_theta_deg BH_phi_deg`。两个天体的方向均按**种子笛卡尔坐标系**定义，命令行角度单位为度。模长均取非负值，BH 的模长须小于 1。

- $\theta$ 从 $+z$ 轴量起，取 $0$ 到 $180$ 度。
- $\phi$ 是自旋在 $xy$ 平面上的投影从 $+x$ 朝 $+y$ 量起的角。输入允许负角和整圈，读回时用 $[0,360)$ 度表示。

每个天体的目标向量为 $\boldsymbol\chi=|\boldsymbol\chi|(\sin\theta\cos\phi,\sin\theta\sin\phi,\cos\theta)$。求解器把两天体共六个旋转参数列为未知量，对这六个目标分量分别施加准局域角动量积分条件。`--chi` 接受同一目标的笛卡尔分量。归档的 `orbit` 文件用笛卡尔分量保存目标。

- NS 在包围恒星的固定坐标球面上积分，扣除重子质心偏移的 $\mathbf c\times\mathbf P$，用种子孤立星的 $M_{\rm ADM}^2$ 归一化。三个质心偏移也参与求解。
- BH 在切除视界上积分，按视界面积和目标 $|\boldsymbol\chi|$ 建立约束。输出自旋用实际视界面积和测得的三个角动量计算 Christodoulou 质量后归一化。

沿用原版命令行约定，省略 `--chi` 和 `--chi-angles` 时六个输入是固定的旋转参数。默认求自由星面并用加密体积分控制重子质量。`--vertical-balance` 还求轨道角速度的 $x$ 分量，使星心的径向和竖直方向力平衡同时成立。

## 在 Sakura 运行

在已分配 MPI 资源的 Slurm 作业内执行。输出目录需是一个新名字。这组数值是 yogao 主参数算例的双倾斜目标。

```bash
cd /sakura/ptmp/yche/test_tilted
source ./env-sakura.sh
srun ./bin/scf_tilted_bhns examples/seed-N11.info tilted-N11.id --chi-angles \
  0.022045407685048604 47.124011333364273 21.801409486351812 \
  0.059715994507334468 25.273468882702407 168.6900675259798 \
  --vertical-balance --volume-mass
srun ./bin/scf_tilted_bhns tilted-N11.id --check 5.9 3.36
```

`--check` 读回谱场，重新装配全域残差、计算自旋和重子质量，并在物理坐标中用独立差分复测两天体的自旋。每个天体的 `target_chi_angles`、`chi_angles`、`finite_difference_chi_angles` 分别给出目标、准局域谱积分、独立差分测量的模长和两个角。零向量的两个角均无定义，沿 $\pm z$ 轴的向量只有方位角无定义，对应输出为 `nan`。在同一归档上可导出采样点的场或测量无穷远质量。

```bash
printf '%s\n' '-19 .5 .75' '-19 .5 -.75' '20 0 0' > points.txt
srun ./bin/scf_tilted_bhns tilted-N11.id --sample points.txt fields.csv
srun -n1 ./bin/infinity tilted-N11.id/fields.dat
```

Test4 新归档的 `orbit` 首行为 `SCF_TILTED_BHNS 2`，`fields.dat` 含全域映射及单份场。`examples/seed-N11.*` 和 `seed-N15.*` 是原版对齐种子。`examples/*.tar.gz`、`QUALITY.md`、`notes/` 和 `validation/` 内原有的日志来自 yogao 的半域版本。读回旧归档时，Test4 将其字段转到全域网格，再按全域离散方程检验。原版程序可复现旧归档的半域残差。

## 编译与回归

```bash
cd /sakura/ptmp/yche/test_tilted
source ./env-sakura.sh
cmake -S . -B build -DCMAKE_CXX_COMPILER=mpig++ -DCMAKE_BUILD_TYPE=Release
cmake --build build -j "${SLURM_CPUS_PER_TASK:-1}"
srun -n1 ctest --test-dir build --output-on-failure
```

`bin` 指向当前构建的 `build/bin`。回归使用南北不对称的解析场，覆盖物理梯度、加密质量积分、域间匹配的 Jacobian、EOS 导数、笛卡尔约束和全域谱文件读写。

## N=11 双倾斜算例

从随包的对齐种子重新求解，得到 195,631 个未知量的方程组。将解存盘后，用当前编译的程序重新读入，最大方程残差为 $3.22\times10^{-11}$，加密体积分的重子质量与目标相差 $2.63\times10^{-10}$。[已收敛全域初值](examples/test4-N11.id/) · [求解日志](validation/test4/N11-solve.log) · [读回检验](validation/test4/N11-check.log)

| 天体 | 目标 $(\chi_x,\chi_y,\chi_z)$ | 谱积分最大分量偏差 | 独立差分复测的方向夹角 |
|---|---|---:|---:|
| NS | $(0.015,0.006,0.015)$ | $1.45\times10^{-15}$ | $8.97\times10^{-4}$ 度 |
| BH | $(-0.025,0.005,0.054)$ | $1.39\times10^{-16}$ | $1.89\times10^{-8}$ 度 |

从这份已保存的解读回，谱积分给出 NS 的 $(\theta,\phi)=(47.12401133°,21.80140949°)$ 和 BH 的 $(25.27346888°,168.69006753°)$。[目标与实测方向角](validation/test4/N11-angles.log)

独立复测在坐标球面上从 shift 的笛卡尔差分重建外曲率，再积分求自旋。该测量的最大分量偏差为 NS 的 $4.90\times10^{-7}$ 和 BH 的 $7.31\times10^{-10}$。[自旋误差](validation/test4/N11-spin.log) · [无穷远质量](validation/test4/N11-infinity.log) · [解析回归](validation/test4/regression.log)
