# Sk-pyscf-delta-k 中文使用说明

**PySCF 杂化 DFT、单重态 TDA 与实验性的张量算术几何界** · [三分钟读懂算法](ALGORITHM.zh-CN.md) · [下载 wheel 安装包](https://github.com/ShokouP/Sk-pyscf-delta-k/releases)

[英文入口](README.md) · [实测数据](RESULTS.md) · [复现步骤](BENCHMARKS.md) · [推导与边界](THEORY.md) · [先例与数据许可](REFERENCES.md) · [MIT 许可证](LICENSE)

**[哪些库仑积分表能装进 200 MB？](saddles/response/MOMENT.md)**　在相距 75 Å 的两份 β-胡萝卜素上，利用[有号矩与协方差](saddles/response/MOMENT-PLUS.md)，把指定稠密网络的 ATG 条件性存储下界从 197.51 MB 提高到 200.81 MB。另一种双矩阵存法占 120.44 MB，整体相对误差上界估计为 7.413%。[假设与复算](saddles/response/MOMENT.md#where-the-geometry-enters)

**[杂化 meta-GGA 的能量和核梯度](saddles/meta/README.md)**　甲醛、尿嘧啶和硝基苯，分别采用 M06-2X 和 TPSSh。相对各组五种对照中的最快者，完整流程提速 1.39–1.86 倍。144 次冷启动全部通过数值检查。新方法可[读取自己的 XYZ](saddles/meta/README.md#use-the-method-on-one-molecule)。计时与 [ATG 张量网络判据的适用边界](saddles/response/PROFILE.md)分开验证。

**[按误差选择同位素计算方向](saddles/local/EXTREMA.md)**　在公开核振动矩阵上，铑催化从 396 个方向降至 283 个，氧同位素从 120 个降至 99 个。完整矩阵分别为 1,584 和 300 列。计数只反映矩阵作用次数。

**[铑催化与碳同位素效应](saddles/local/RHODIUM.md)**　四个 132 原子的公开结构，回放共用 396 个方向，完整矩阵合计 1,584 列。逐次还原实验数据后，第一组碳位点差异超出两条路径任意加权可达的范围。计算只考虑公开数值的末位舍入，实验噪声仍需另计。

**[有机催化与氧同位素效应](saddles/local/README.md)**　两个 43 原子过渡态的完整力常数矩阵各有 129 列。用公开矩阵回放，分别查 49 和 47 个方向就能同时解析两种单标位置和双标。这里统计方向数，实际 DFT 耗时另计。[误差推导](saddles/local/BOUND.md) · [与实验比较](saddles/local/README.md#the-chemistry)

**[半精度存储会改变同位素效应的方向吗？](saddles/CERTIFICATE.md)**　同样的 [78 字节系数](saddles/STORAGE.md)，协调舍入在三组 PBE0 测试中均保留了氢氘反应快慢的方向。几何与质量另存。[读取样例](saddles/transfer/archives/)

**[从两个给定结构算到速率比](saddles/PAIR.md)**　氟离子与氯甲烷的单线程计时，最快的原生中心对照为 17.20 秒，改进后 12.04 秒，约快 1.43 倍。[另两组溴甲烷测试](saddles/REUSE.md)分别快 1.62 倍和 1.41 倍。各路线都用 7 次位移梯度，不含过渡态搜索。

**[氢氘同位素效应](saddles/RATES.md)**　氟离子与氯甲烷在 302 K 的速率比，用 14 次位移梯度得到 0.97120，完整 66 次为 0.97123，实测为 0.90 ± 0.02。模型低估了同位素效应。[复算与原始数据](saddles/RATES.md#reproduce-the-comparison) · [溴甲烷两项事前固定的预测与实验对照](saddles/SCORE.md)

**[过渡态与振动频率](saddles/README.md)** 调整积分网格与分子的相对朝向，平面氨与对称氟取代反应分别用 2 和 4 次位移梯度得到全部内部频率。[复算方法](saddles/RUN.md) · [许可](saddles/LICENSE.md)

**[能量与核梯度研究](gradients/README.md)** 已提供 365 次计时及标准库复核脚本。八个构型对各自最快达标对照的单线程几何平均加速为 1.37 倍。[新增研究记录采用 CC BY 4.0](gradients/LICENSE.md)。已发布的安装包保持不变。

这个项目给 PySCF 增加了一个实数闭壳层分子杂化 DFT 求解器，还提供固定轨道上的单重态 TDA 垂直激发计算。给出核坐标后，可以得到单点总能量、密度矩阵、轨道梯度、回退状态和分段耗时。需要比较分子取向、氢键或离子对时，可以直接对同一输入再跑一次原生 PySCF。

## [Mixed-Precision Exchange in PySCF and Storage Bounds for Coulomb Tensors](https://doi.org/10.5281/zenodo.25690033)

Shengyuan Sun 与 Yian Wang 共同第一作者。[Zenodo 预印本和补充材料](https://zenodo.org/records/25690033) · [论文对应的代码和数据](https://github.com/ShokouP/Sk-pyscf-delta-k/tree/coulomb-v1) · [复算步骤](https://github.com/ShokouP/Sk-pyscf-delta-k/blob/coulomb-v1/experiments/README.md)

| 计算 | 原生 PySCF | 本文方法 | 加速比 | 最大绝对能量差 |
|---|---:|---:|---:|---:|
| [咖啡因](results/core-4.json)，完整 PBE0/def2-SVP 自洽计算 | 41.54 秒 | 20.72 秒 | **2.00 倍** | 2.14 × 10⁻¹¹ Hartree |
| [反式偶氮苯](experiments/observations/sector-diffuse.json)，五个单重态 | 337.02 秒 | 144.66 秒 | **2.33 倍** | 2.01 × 10⁻⁸ eV |
| [雌二醇](experiments/observations/estr-packed.json)，三个单重态 | 1031.26 秒 | 461.08 秒 | **2.24 倍** | 8.88 × 10⁻⁸ eV |

**基态。** 14 组单线程重复测试的加速比中位数为 **1.77 倍**。咖啡因只做网格校正需要 29.49 秒，加入增量交换又加速了 1.42 倍。四线程下，咖啡因和甲苯都以单用网格校正更快。

**激发态。** 后两行是固定基态轨道的四线程 CAM-B3LYP 单重态 TDA，每种方法各计时一次，计入预计算与原生残差检查，扣除两者共用的基态计算。利用对称分块或轨道对的交换对称性，保留的交换数组均能放进 384 MB。表中误差衡量与相同数值目标的一致程度。下文的 ATG 结果回答存储问题。

**早期单线程对照（v0.1.0）。** 反式偶氮苯的五个单重激发态，在两边都计入原生残差检查时，原生求解用时 842 秒，带偏迹保护的投影算法用时 405 秒。与整表单精度相比，最大能级差缩小约 1.9 倍，振子强度最大偏差缩小约 4.7 倍。见[原始记录](results/photo-azobenzene.json)。这里是一轮计时，基态轨道已固定。

## 0.2.0 版的张量算术几何能做什么

**在拟合前排除达不到精度的存储方案。** 对两个相距 80 Å、方向相同的 β-胡萝卜素，先免费扣掉任意单体项，再要求剩余库仑积分表的相对 Frobenius 误差不超过 10%。示例预算为 200 MB，两个候选环按尺寸只需 198.66 MB。若所引谱定理成立，在每项两条对角键的维数乘积不超过 1600、四个核分别完整存储、每个系数占两字节的条件下，即使允许任意多项相消，达标也至少要 **202.42 MB**。这能省去一类无效拟合。预算依据已算出的界选取，现有数据无法证明 ATG 让日常 DFT 跑得更快。

**实际存下了什么。** 另一种表示用两张单精度矩阵加局部校正，合计 **125.61 MB**。余表整体误差上界约 7.34%。另用四中心积分直接算了共轭链上 88 个碳轨道构成的子表，校正后的局部相对误差估计小于 7×10⁻¹⁰。80 个超过幅度阈值的模型耦合，符号错误从 3 个降到 0 个。这里的局部检查覆盖拟合所用的空间，轨道来自简化模型，不能据此预测实际光化学速率。构造用到了分子矩、小矩阵奇异值分解和局部校正。ATG 提供的是竞争方案的条件性下界。

[下界条件与推导](CENTERED.md) · [局部直接复算](LOCAL.md) · [按步骤运行](experiments/README.md) · [算法先例](REFERENCES.md) · [入门笔记本](examples/quickstart.ipynb)

**更大的激发态算例。** 固定轨道的 CAM-B3LYP 计算中，反式偶氮苯五个单重态和雌二醇三个单重态的稠密交换表分别需要 462.42、1413.16 MB。利用对称分块或双三角存储后，保留的交换数组分别占 127.21、360.03 MB。仍需另外准备库仑因子和工作区内存。[计时和原生残差](experiments/README.md)列出了各自使用的基组。

## 先看实测

下表全用 PBE0 与密度拟合。时间包含建分子、积分、试算、目标网格检查和必要回退。以一条 CPU 线程运行，按中位秒数计算加速比。咖啡因采用 def2-SVP 和 3 级网格，每法预热一次后交错跑三次。后三行采用 6-31G(d) 和 2 级网格，每法跑两次，交换先后顺序。

| 分子 | AO 数 | 原生秒数 | 增量秒数 | 加速比 | 最大总能量差，Hartree |
|---|---:|---:|---:|---:|---:|
| [咖啡因](results/core-4.json) | 246 | 41.54 | 20.72 | 2.00 倍 | 2.14e-11 |
| [雌二醇](results/large-1.json) | 328 | 85.39 | 55.98 | 1.53 倍 | 4.55e-12 |
| [士的宁](results/large-2.json) | 394 | 158.16 | 92.39 | 1.71 倍 | 1.82e-12 |
| [河豚毒素](results/large-3.json) | 342 | 102.35 | 60.04 | 1.70 倍 | 1.09e-11 |

**复现后三行需要显式设置** `--basis "6-31g*" --level 2 --memory 3200 --cap-mb 1500`。雌二醇、士的宁、河豚毒素的额外交换缓存分别为 840.02、1400.85、903.43 MB。默认 384 MB 下会禁用相应缓存，请查输出中的 `disabled_reason`。咖啡因用的是默认的 `--cap-mb 384 --memory 850`。缓存额度只涵盖指定数组。

表中的差值只回答同一计算目标的数值复现问题。咖啡因只换网格时用时 29.49 秒，继续启用混合精度增量后用时 20.72 秒。只回放相同密度的 K，原生、单精度重建、基础增量分别耗时 11.63、5.91、3.95 秒。这个局部倍率不能直接用于整次自洽计算。

默认基态结果来自网格校正、混合精度及增量更新。甲苯四线程测试中，原生、只换网格、增量方案分别为 3.11、2.09、2.13 秒。相对只换网格，增量方案在这里没能继续提速。

**张量算术几何在旧版起了什么作用？** v0.1 的单重态 TDA 筛选阈值为 16。在八张固定交换表上，筛选全部触发。直接保护两个偏迹时，系数和测试向量上的交换作用逐位相同。丙烯醛的标量方案还给出更小的最大激发能差。这里比较的是数值舍入，不能说明实验预测更准。参见[对照与局限](FINDINGS.md)。

## 一、安装和第一次运行

只安装求解器时可以直接用 0.2.0 版 wheel。下文中引用 `examples/` 的命令还需要下载源码。

~~~bash
python -m pip install https://github.com/ShokouP/Sk-pyscf-delta-k/releases/download/v0.2.0/sk_pyscf_delta_k-0.2.0-py3-none-any.whl
python -m deltak --version
python -m deltak --help
~~~

### 下载源码和示例

建议从全新的 64 位 CPython 3.12 环境开始。先确认目标平台可以安装 PySCF。开发时使用了 Windows、Python 3.12.10 和 PySCF 2.15.1。程序依赖 PySCF 的内部接口，换版本后先跑测试。

~~~bash
git clone https://github.com/ShokouP/Sk-pyscf-delta-k.git
cd Sk-pyscf-delta-k
python -m venv .venv
~~~

Windows PowerShell 用 `.\.venv\Scripts\Activate.ps1` 激活环境。如果当前终端不允许执行激活脚本，可以直接用 `.\.venv\Scripts\python.exe` 替换下文的 `python`。Linux 和 macOS 用 `source .venv/bin/activate`。

~~~bash
python -m pip install --upgrade pip
python -m pip install .
python -m deltak examples/water.xyz --compare
python -m unittest discover -s tests -v
~~~

需要复现本仓库的依赖组合时，先用 `python -m pip install -r requirements-tested.txt` 安装记录的版本。要修改代码并立即使用，选 `python -m pip install -e .`。需要检查分子立体化学、重新生成部分结构或计算额外的 D3(BJ) 色散修正时，用 `python -m pip install ".[geometries,dispersion]"`。普通单点计算不依赖这两个扩展包。

## 二、输入自己的分子

把坐标保存为 XYZ 文件，第一行是原子数，第二行是注释，后面每行依次写元素和三个笛卡尔坐标，单位为 Å。程序只读取核坐标，形式电荷和键级不会从注释里自动导入。净电荷必须通过 `--charge` 指定，默认 0。只有双占闭壳层单重态且至少有一个空轨道的分子适用。

~~~text
3
water
O   0.000  0.000  0.000
H   0.000 -0.757  0.587
H   0.000  0.757  0.587
~~~

先查看内存需求，再算能量和原生误差。输出文件必须是新文件，父目录需要存在。

~~~bash
python -m deltak examples/caffeine.xyz --estimate
python -m deltak examples/caffeine.xyz --xc PBE0 --basis def2-svp --method delta --compare --out caffeine.json --save caffeine.npy
python -m deltak examples/naphthalene.xyz --target eri --basis def2-svp --compare
python -m deltak examples/iodobenzene.xyz --xc CAM-B3LYP --basis def2-svp --ecp I=def2-svp --compare
python -m deltak examples/betaine.xyz --method witness --compare
python -m deltak examples/toluene.xyz --method collective --screen-error 0.01 --compare
python -m deltak --help
~~~

### 怎么选算法

| 参数 | 用途 |
|---|---|
| `--target df` | 默认选项。目标和对照都使用密度拟合的库仑、交换矩阵。混合泛函里的精确交换项仍有 RI/DF 拟合误差。 |
| `--target eri` | 在细网格上计算常规四中心库仑和交换积分。中间试算仍可用密度拟合。 |
| `--method native` | 全程目标网格、原生 J/K，使用相同的最终轨道梯度和能隙检查。 |
| `--method grid` | 仅启用粗细网格能量和势匹配，保留原生双精度 J/K。 |
| `--method mixed` | 粗网格用单精度重建 K，完全相同的已表示密度可以复用。 |
| `--method delta` | 默认策略。变化大或更新秩太高时重建，小变化分正负谱更新，未表示的尾项留到下一步。 |
| `--method witness` | 实验选项。用算术张量几何的两对共享指标相关界筛选原子块，对选中的方向保留投影响应。 |
| `--method all_traces` | 跳过筛选，保留所有原子的迹方向，供对照。 |
| `--method one_trace` | 用全分子权重迹作单通道筛选。命中时只保留这一条通道。 |
| `--method collective` | 在单通道上加入受约束的余项估计，保持两侧加权偏迹。 |
| `--screen-error 0.10` | 基态几何筛选假定的相对块误差。可用 `0.01` 试更严格的假设。该值不控制能量误差。 |

纯 PBE 没有需要这套程序加速的 HF 精确交换项。支持 PBE0、B3LYP、M06-2X、CAM-B3LYP 和 WB97X。后两种需要分别计算全程和长程交换。碘苯例子里的标量有效芯势替代碘的 28 个内层电子，未加入自旋轨道耦合。不能据此推断重原子的精细能级、系间窜越或光解分支。

### 精度和内存

| 参数及默认值 | 含义 |
|---|---|
| `--level 3 --cheap 0` | 目标网格和试算网格。须满足 0 ≤ cheap < level ≤ 9。 |
| `--grad 1e-5` | 终点原生轨道梯度范数阈值。这里的梯度针对电子轨道旋转。 |
| `--defect 1e-7` | 粗细模型校正后的能量缺陷上限，单位 Hartree。 |
| `--tail 8e-5` | 正交坐标中的密度余项范数，取值从 0 到 0.2，右端不含。松收敛阶段使用五倍值。实验筛选策略还有至多四倍的自适应系数。 |
| `--steps 2` | 最多两次校正求解，可设为 1 至 6。失败后运行完整原生细网格迭代。 |
| `--memory 850 --cap-mb 384` | 前者给 PySCF 软内存预算，后者限制额外展开的单精度积分缓存总量，单位十进制 MB。两者均不能限制进程总占用。 |
| `--auxbasis` | 手动选择 JK 拟合辅助基组。默认由 PySCF 选择。 |
| `--threads 1` | 命令行设置的 BLAS 和 OpenMP 线程数。 |

对硝基苯胺的 M06-2X/def2-SVP 测试在默认两次校正后回退。单次试验把上限改成 `--steps 5` 后达到约 1.12 倍，而把试算网格加密成 `--cheap 1` 后约为 0.87 倍。比较不同设置时要固定目标网格。

减小尾项容差通常会增加工作量。设成 0 仍会保留单精度运算。要求目标算符完全用原生路径时选 `--method native`。如果只想去掉 RI 目标近似，选 `--target eri`。基组名称含星号或括号时建议加引号。

### 怎么读结果

- `energy` 是包含核排斥项的总能量，单位 Hartree。`grad` 是轨道梯度范数。`gap` 是占据与空轨道两个 Fock 对角块的边界特征值之差。
- `frozen_fock.projector_F` 和 `sin_theta_max` 估计固定当前 Fock 矩阵再对角化一次的占据投影差、最大主角正弦的上界。`linear_drop_Eh` 对应这个固定算符上线性目标的最大下降量。三者均按精确算术公式用浮点数求值，不能用作自洽总能量误差上限。
- `accepted=matched` 表示通过目标网格原生检查，`fallback` 表示最后使用了原生迭代，`native` 表示主动选择原生。若原生也无法通过，程序会报错。
- `disabled_reason` 或 `lr_disabled_reason` 非空时，对应通道因内存或积分格式限制使用原生计算。要先检查实际运行路径，再解释加速比。
- `update_counts` 记录重建、低秩更新、余项预测、复用和高精度刷新次数。`steps` 给出每一步的秩、余项范数和用时。长程通道另有记录。
- `--compare` 额外输出 `comparison`。其中 `delta_E_Eh` 是本次减原生的能量差，`delta_P_F` 是正交基中单自旋投影矩阵差的 Frobenius 范数，`delta_dipole_D` 是偶极矩向量差的模，`delta_lowdin_e` 是逐原子的 Löwdin 电荷差。
- `--save` 保存的矩阵用 `numpy.load("caffeine.npy", allow_pickle=False)` 读取。它按 PySCF 的 AO 顺序自旋求和，电子数为 `trace(S @ D)`。
- `wall_s` 包含建分子和第一次求解，另做的原生对照、文件输出与解释器启动不计入。正式比较用交错计时，避免只看一轮。

## 三、大分子与次级相互作用

下面的下载命令会联网。数据单独存在 `inputs`。不运行下载器时，常规计算只使用本机文件。默认拒绝覆盖已有数据。

~~~bash
python examples/public_inputs.py inputs estradiol strychnine tetrodotoxin --validate
python -m deltak inputs/strychnine.xyz --basis "6-31g*" --estimate
python -m deltak inputs/estradiol.xyz --basis "6-31g*" --level 2 --memory 3200 --cap-mb 1500 --compare
python -m deltak examples/salicylaldehyde-in.xyz --compare
python -m deltak examples/salicylaldehyde-out.xyz --compare
python -m deltak examples/sodium-acetate.xyz --compare
python examples/s66.py inputs
python -m deltak inputs/s66-24.xyz --memory 1450 --cap-mb 520 --level 2 --compare
~~~

大分子文件采用 PubChem 单一构型。请分别确认构型、质子化状态、溶剂和总电荷是否符合研究问题。这里取到的三个大分子记录均未含非零形式电荷。甜菜碱结构中有正负形式电荷，乙酸钠是固定接触离子对。水杨醛的两次计算只翻转羟基，差值含其他取向效应。S66 的 17、24、26 号分别是氢键尿嘧啶二聚体、堆叠苯二聚体和堆叠尿嘧啶二聚体。

要从二聚体总能量算结合能，可直接用上一步下载的 S66 第 24 号坐标。依次运行二聚体、两个单体和带对方基函数的两个单体。这一组命令需要额外安装 `dftd3`。如不计算 D3(BJ)，在第二条命令后加 `--no-d3`。

~~~bash
python bench.py --suite s66 --index 2 --data-dir inputs --pair --out check-pair --repeat 1 --warmup 0 --level 2 --memory 1450 --cap-mb 520
python interactions.py check-pair/s66-2.json --data-dir inputs --out check-pair
python counterpoise.py check-pair/s66-2.json --data-dir inputs --out check-pair
python summarize.py check-pair
~~~

比较取向、吸附或结合时要计算各项之差。单个总能量匹配并不能保证结合能符合实验。建议对关键构型至少检查电荷、偶极矩、能隙和更紧的原生解，并单独评估基组、网格、色散、基组重叠误差和环境。

### 怎么判断化学结论受不受影响

水杨醛的羟基从朝内转到朝外，原生算法给出能量上升 13.95262 kcal/mol，偶极矩的大小增加 0.986909 D。加速版对这两个变化量的偏差分别是 2.78e-9 kcal/mol 和 4.20e-5 D。这个构象能差还包含其他取向效应。甜菜碱与乙酸钠两例则可分别检查两性离子和离子对，具体见[原始电荷变化](RESULTS.md)。

堆叠苯二聚体在 PBE0/def2-SVP 下，未校正的相互作用能为 +0.1815 kcal/mol。加上两体 D3(BJ) 色散贡献为 −3.8421，再做反平衡校正为 −2.7018。最后一项的算法间差值仅 2.74e-8 kcal/mol。[Shi 等人的两组理论估计](https://arxiv.org/pdf/2412.16405#page=53)分别是 −2.70、−2.33。求解器重现同一近似的精度和选定物理近似的精度需要分别判断。

## 四、激发态与 Python 接口

~~~bash
python photo.py formaldehyde --data-dir examples --basis def2-svp --xc CAM-B3LYP --states 3 --fp64 --adaptive --out runs
python examples/public_inputs.py inputs acrolein nitroaniline azobenzene
python photo.py acrolein nitroaniline --data-dir inputs --xc CAM-B3LYP --states 3 --out runs
~~~

激发态路径对同一组收敛轨道求单重态 Tamm–Dancoff 近似的垂直激发能和长度规范振子强度。比较时按激发向量重叠匹配，并用原生响应算符重新检查残差。近简并时优先检查子空间重叠。该路径与基态加速分开计时。它没有验证非绝热动力学、锥形交叉、跃迁速率或光反应产率。

~~~python
from pyscf import gto
from deltak import solve

mol = gto.M(atom="examples/toluene.xyz", basis="def2-svp", spin=0, verbose=0)
info, density = solve(mol, xc="PBE0", method="delta", target="df", level=3)
print(info["energy"], info["grad"], info["accepted"], density.shape)
~~~

固定轨道的 TDA 也可以直接从 Python 调用。下面用小分子的原生密度拟合解作为共同参考。

~~~python
from pyscf import dft, gto, lib
from deltak.tda import roots

lib.num_threads(1)
mol = gto.M(atom="examples/formaldehyde.xyz", basis="def2-svp", verbose=0)
mf = dft.RKS(mol, xc="CAM-B3LYP").density_fit()
mf.grids.level = 2
mf.small_rho_cutoff = 0
mf.conv_tol, mf.conv_tol_grad = 1e-11, 1e-7
mf.kernel()
result, vectors = roots(mf, mode="adaptive", nstates=3, tol=5e-7)
print(result["eV"], result["oscillator"], result["residual_Eh"])
~~~

`fp64` 和 `fp32` 保存整张占据–虚轨道交换表。`scalar` 只把平均对角值留在双精度。`witness` 达到筛选阈值后把两侧偏迹留在双精度。`adaptive` 还会依据余表量化误差界选择单、双精度。单精度整表约需 4 × (占据轨道数 × 空轨道数)² 字节，默认 384 MB 对应维数上限 9,797。库仑因子、网格和工作数组还需另备内存。丙烯醛同一根的算法间差异约为千万分之一 eV 或更低，而最低弱跃迁 3.819 eV 与[气相实测吸收峰 3.69 eV](https://research.vu.nl/ws/portalfiles/portal/2615603/234274.pdf#page=5)仍相差约 0.13 eV。

每次更改几何、基组、交换核或体系都需要新缓存。请勿跨任务共享可变的 `DeltaK` 实例。程序没有实现解析核梯度、周期固体或开壳层求解。

## 五、遇到问题时

| 现象 | 处理 |
|---|---|
| 没有匹配的 PySCF 安装包 | 先在新的 64 位 CPython 3.12 环境中确认能单独安装 PySCF，再安装本项目。更改 PySCF 大版本后请跑完单元测试。 |
| 找不到辅助基组或 ECP | 检查基组、元素与 ECP 的实际对应关系。可用 `--auxbasis` 明确指定拟合基组。不同算法的对照必须使用相同设置。 |
| 内存不够，或者 `disabled_reason` 非空 | 用 `--estimate` 估算。若无法留出工作空间，可减小 `--cap-mb` 让该通道用原生 J/K。更换基组会改变数值目标。 |
| 出现 `fallback` | 先读 `stages` 中的 `fine_grad`、`fine_gap` 和 `defect`。回退后的能量仍要通过原生终点检查，回退的耗时已计入结果。 |
| 原生也无法通过验收 | 检查总电荷、闭壳层假设、坐标单位和基组线性相关，必要时在 PySCF 里检查占据、初猜和稳定性。不要仅为了通过而放松阈值。 |
| 结果文件已经存在 | 更换输出文件或新建结果目录。脚本拒绝覆盖上一次的原始读数。 |

## 六、复现与许可

[实测表](RESULTS.md)链接到每项原始 JSON。[复现说明](BENCHMARKS.md)给出运行顺序、依赖、计算参数和不确定性。[数学说明](THEORY.md)区分精确算术恒等式、依赖谱定理的结论和启发式实现。源码采用 [MIT 许可证](LICENSE)。第三方程序和数据沿用各自许可，见[出处与使用范围](REFERENCES.md)。
