# 四维单位距离猜想 · 资料包

**整理日期**：2026-12-02
**主题**：四维及以上的单位距离问题 $f_d(n)$——现状、证明思路、AI4Math 路线

## 一句话结论

四维已完全解决（Brass–van Wamelen 精确公式）；$d\ge4$ 的首项早已是定理（Lenz 构造 + Erdős–Stone）；偶数维已精确。奇数维的 $n^{4/3}$ 项阶已定；球面与射影方向两个版本的归一化极限存在性仍为 **OPEN**。阶段 11 自查撤回阶段 7 的球面 limsup 倍数结论与“射影收敛可推出球面收敛”；现行球面严格上界为 $(2^{2/3}+2)(687/400)^{1/3}=4.2961\ldots$。“超可加性 + 多项式上界 ⇒ 归一化收敛”的直接路线已被显式反例否定；阶段 6 进一步证明加上 $O(n^{1/3})$ 稳定增量仍不够，必须利用几何构型的更强刚性。阶段 4 的 Class A 图 $C_4$-free 前提也已被反证；阶段 8 进一步证明 Class A 对有限图普遍，并可嵌入 $E/m\to\infty$ 的序列，因此有限禁图／禁 minor 路线全部关闭。M1/M2 仍需新的定量 crossing 结构定理。

**阶段 15–16（从头审视 / 另辟蹊径）新增**：本项目目标 $f_{S^2}(m)$ **就是** Swanepoel（2009）§1.1 所述奇数维的已知唯一障碍 $f(m)$——目标从"自选难题"重定位为"文献公认障碍"（一手原文核对）。由此推出**奇数维精确归约** $u_d(n)=t_p(n)+f(n/p)+O(n)$（$p=(d-1)/2$，奇数 $d\ge7$），二阶项常数 $=c_{S^2}/p^{4/3}$，并给出**文献中从未出现的 Erdős–Pach $c_1(d)$ 显式数值下界**（$d=5$ 时 $0.3749454773\ldots$，$d=7$ 时 $0.2183633629\ldots$，$d=15$ 时 $0.0705576423\ldots$）。同时定位**$d=5$ 的独立范围缺口**：$d=5$ 时障碍函数是 $g(m)$（*任意*半径球面），半径自由度是 $d\ge7$ 所无（$d\ge7$ 强制 $1/\sqrt2$），故 $f$ 不决定 $u_5$。三条迁移路线判定：A（文献坐标重定位）采纳并完成；B（迁移 CEGSW 1990 球面直接法）降级为长期备选（可把球面上界从 $4.79$ 压到 $1.90$，但需重写阶段 3）；C（改进 crossing lemma）重新表述为"**自极性约束下的 Szemerédi–Trotter 锐稳定性**"——这是唯一非循环瓶颈。

**阶段 17（2026-12-02 晚）新增**：三处修订/纠正。**(i) 图类纠正**——阶段 3 承载 crossing lemma 的那张图是**射影极性线路径图**（同极性线上相邻点连边），**不是**项目此前核对的正交图；新脚本 `selfpolar_path_graph.py` 给出 8 点显式 $C_4$ 见证与 6 点三角形见证，证明它**含 $C_4$ 且不总二分**，故 $16/243$ 与 $16/289$ 都不能搬到阶段 3。**(ii) 范畴修订**——阶段 14 用"普适 crossing 常数上界 $1/8$ / $8/(9\pi^2)$"判 improved crossing lemma 路线"逻辑等价于目标"，但普适上界约束**所有图**，阶段 3 需要的是**特定图类**的常数；CRSW 2018（arXiv:1811.08071）的类受限 crossing constant 框架表明类常数**可以**大于 $1/8$。该路线改为「**数量级关闭、范畴重开**」，并派生主线 1'："证明该图族类受限常数 $>1/8$"——形式上独立于主目标、几乎无人研究。**(iii) $d=5$ 缺口升级为两条命题**——新证精确结构定理 $r<1/\sqrt3\Rightarrow u_r(m)\le\lfloor m/2\rfloor$（Gram 半正定），故自由半径只需关注 $r\in[1/\sqrt3,1]$；文献核实显示**除 $r=1/\sqrt2$ 外没有任何半径有 $\Omega(m^{4/3})$ 构造**（其余只有 $\Omega(m\sqrt{\log m})$），于是 $d=5$ 归约为「其他半径的 $m^{4/3}$ 构造」或「半径刚性」二选一；`sphere_radius_scan.py` 完成数值首轮：$r=1/\sqrt2$ 处优化器逐点复现 EHP 计数且无法改进，其余半径只找到 $\approx m$ 条边。

必须区分射影方向数 $r$ 与真正球面点数 $m$。EHP 球构造的射影方向比值为 $0.5951888450924668\ldots$；把每个方向同时换成 $p,-p$ 后，球面点集构造比值为 $0.9448033988195195\ldots$。自极性点—线关联 + Büngener–Kaufmann（2024）给出射影版本上界
$$\limsup_{r\to\infty}\frac{f_{\mathbb{RP}^2}(r)}{r^{4/3}}\le\left(\frac{687}{400}\right)^{1/3}=1.197564504757639\ldots.$$
球面点集投影后每个方向重数为 $1$ 或 $2$。阶段 7 曾用单/双方向分解及射影正交图无 $C_4$ 的交叉边 Jensen 界声称消去粗略投影的因子 $4$；**阶段 11 已撤回**：该推导漏掉 $m^{1/6}$ 标度因子（由 $B\le b\sqrt a+a$ 只能得 $B/m^{4/3}\le y\sqrt x\,m^{1/6}+x\,m^{-1/3}$）。当前可证的球面 limsup 上界是
$$\limsup_{m\to\infty}\frac{f_{S^2}(m)}{m^{4/3}}\le(2^{2/3}+2)\left(\frac{687}{400}\right)^{1/3}=4.296144164167331\ldots,$$
它优于粗略乘 $4$ 的 $4.7903\ldots$，但弱于已撤回的 $1.9010\ldots$。对径倍增下界与“$2^{2/3}\liminf_{\mathbb{RP}^2}\le\liminf_{S^2}$”仍成立；反向归约与射影收敛⇒球面收敛重新为 **OPEN**。这些是 **limsup/liminf 结论**，不是已存在极限的等式。
仅用 Ackerman 定理并修正归一化后，射影较弱基线为 $(29/16)^{1/3}=1.219249740268328\ldots$；其球面对应基线 $(29/4)^{1/3}$ 随阶段 7 撤回。立方体射影方向严格值 $0.5886668702935754\ldots$ 及一般固定有界凸体的构造渐近公式已证明（研究日志阶段 1C）；它不是当前最优下界。

## 目录

```
四维单位距离猜想/
├── README.md
├── 报告/
│   ├── 四维及以上单位距离_深度研究报告.md   # 主报告（约 2 万字）
│   ├── 球面常数_研究日志.md                 # 阶段证明、状态与思维链接口
│   ├── 项目诊断与路线建议.md                 # 自查诊断与路线重排
│   └── 从头审视_另辟蹊径_路线评审.md        # 阶段 15–16：文献坐标 + 三条迁移路线判定
├── 图/
│   ├── fig_phase.png    # d=4 相变：首项常数随维数
│   ├── fig_lenz.png     # Lenz 构造：正交圆 / 球
│   └── fig_ehp.png      # EHP 整数方向构造的常数
├── 代码/
│   ├── ehp_probe.py       # 射影方向/对径倍增球面点集精确计数（--shape ball/cube --antipodal）
│   ├── ehp_affine_scan.py # Class A/B 路径图、旧表取证与随机仿射图扫描
│   ├── ehp_asymptotic.py   # 球/立方体严格常数与区间证书
│   ├── sphere_upper_bound.py # 自极性点—线上界与严格有理数证书
│   ├── stage6_certificates.py # C4 反例、二分常数审计、Class A 直接几何交叉公式、稳定增量反例
│   ├── ehp_shapes.py       # 一般凸体/长方体形状的 QMC 探针
│   ├── alpha_bk_barrier.py # 阶段 12：α≤1−ε 路线证伪
│   ├── affine_crossing_criterion.py # 阶段 13：(10.1) 仿射参数化与 α 数值
│   ├── crossing_constant_barrier.py # 阶段 14：crossing 常数通式与循环性判定
│   ├── odd_dimension_reduction.py # 阶段 15–16：奇数维归约与 c₁(d) 显式下界
│   ├── alternative_routes.py # 阶段 15：三路线可行性核验（文献坐标/CEGSW/敏感度）
│   ├── selfpolar_path_graph.py # 阶段 17：射影极性线路径图 G 的图类结构（C₄/二分性）
│   ├── sphere_radius_scan.py # 阶段 17：d=5 任意半径扫描（结构表/EHP 计数/启发式）
│   └── make_figs.py       # 重绘三张图
└── 数据/
    ├── ehp_results.json      # 立方体 L=4..20 的精确计数
    ├── ehp_ball_results.json # 球 L=4..20 的精确计数
    ├── ehp_affine_forensics.json   # Class A strict/closure 旧表对照
    ├── ehp_cyclic_forensics.json   # Class B 独立断点搜索范围
    ├── ehp_affine_ball_L16.json    # 球 L=16 的 5 个共同仿射图
    └── sphere_radius_scan.json     # 任意半径扫描的机读结果
```

## 阅读顺序

1. `报告/四维及以上单位距离_深度研究报告.md` 的 **§0 摘要**（六句话）与 **§2 总表**（按维数查表）。
2. **§4 “最后一程”**：球面与射影问题的精确口径、已知 liminf/limsup 区间及开放项。
3. **§6 “AI4Math 助力方案”**：90 天工作包、工具矩阵与反面模式。

## 复现

在资料包根目录运行：

```bash
python3 代码/ehp_probe.py --shape ball       # 球构造：射影方向版本，L=4..20 精确计数
python3 代码/ehp_probe.py --shape ball --antipodal # 对径倍增后的球面点集版本
python3 代码/ehp_probe.py --shape ball --json > 数据/ehp_ball_results.json
python3 代码/ehp_probe.py --shape cube       # 立方体构造：有限数据仅作对照
python3 代码/ehp_probe.py --shape cube --json > 数据/ehp_results.json
python3 代码/ehp_affine_scan.py --shape ball --Ls 4 6 8 --trials 20
python3 代码/ehp_affine_scan.py --shape ball --Ls 4 6 8 --path-model independent-cuts --cut-starts 4
python3 代码/ehp_affine_scan.py --shape ball --Ls 16 --trials 5 --output 数据/ehp_affine_ball_L16.json
python3 代码/ehp_asymptotic.py --check-lattice --check-counts # 统一误差账本 + 严格区间 + Möbius 计数核对
python3 代码/sphere_upper_bound.py           # OPEN 状态、双版本上界、有限界与旋转证书
python3 代码/sphere_upper_bound.py --json    # 机读证书
python3 代码/stage6_certificates.py           # C4 反例、Class A 直接几何交叉公式、稳定增量反例
python3 代码/stage6_certificates.py --skip-sampling # 只跑精确证书
python3 代码/ehp_shapes.py --power 20         # 一般凸体归一化与形状 QMC 探针
python3 代码/odd_dimension_reduction.py       # 奇数维归约 u_d(n)=t_p(n)+f(n/p)+O(n) 与 c₁(d) 显式下界
python3 代码/odd_dimension_reduction.py --json > 数据/odd_dimension_reduction.json
python3 代码/alternative_routes.py            # 三条迁移路线可行性核验（文献坐标/CEGSW/敏感度表）
python3 代码/selfpolar_path_graph.py           # 阶段 17：阶段 3 图 G 的 C₄/diamond/K₄/二分性
python3 代码/selfpolar_path_graph.py --json
python3 代码/sphere_radius_scan.py             # 阶段 17：d=5 任意半径扫描（结构表/EHP 计数/启发式）
python3 代码/sphere_radius_scan.py --json > 数据/sphere_radius_scan.json
python3 代码/make_figs.py                     # 图片写到 图/
```

依赖：Python 3 + NumPy；`ehp_shapes.py` 另需 SciPy；`make_figs.py` 另需 matplotlib。`ehp_asymptotic.py`、`sphere_upper_bound.py`、`odd_dimension_reduction.py`、`alternative_routes.py`、`selfpolar_path_graph.py` 只依赖 Python 标准库；`sphere_radius_scan.py` 需 NumPy。

## 关键文献

- Erdős Problem #1085（高维总览）：<https://www.erdosproblems.com/1085>
- Swanepoel, *Unit distances and diameters in Euclidean spaces*, arXiv:0707.0213 / Discrete Comput. Geom. 41 (2009) 1–27（**奇数维障碍 $f(m)$/$g(m)$ 的原始陈述在 §1.1**；阶段 15 的一手依据）
- Erdős–Pach, *Variations on the theme of repeated distances*, Combinatorica 10 (1990)（奇数维 $n^{4/3}$ 项阶的来源；只陈述"存在 $c_1(d),c_2(d)>0$"，未给显式常数）
- Clarkson–Edelsbrunner–Guibas–Sharir–Welzl, *Combinatorial complexity bounds for arrangements of curves and spheres*, Discrete Comput. Geom. 5 (1990) 99–160（CEGSW 1990；球面单位距离 $O(m^{4/3})$ 的来源，只给指数未给简洁显式常数）
- Büngener–Kaufmann, *Improving the Crossing Lemma by Characterizing Dense 2-Planar and 3-Planar Graphs*, [arXiv:2409.01733](https://arxiv.org/abs/2409.01733)（2024；当前球面上界依赖此定理）
- Bekos–Bose–Büngener–Dujmović–Hoffmann–Kaufmann–Morin–Odak–Weinberger, *On k-Planar Graphs Without Short Cycles*, GD 2024, [arXiv:2408.16085](https://arxiv.org/abs/2408.16085)（\(C_4\)-free crossing 常数；不适用于当前 Class A 图）
- Ackerman, *On topological graphs with at most four crossings per edge*, Computational Geometry 85 (2019), 101574；[arXiv:1509.01932](https://arxiv.org/abs/1509.01932)（较弱基线）
- Dowden, *Extremal C4-free/C5-free planar graphs*, [arXiv:1512.04385](https://arxiv.org/abs/1512.04385)
- Tóth, *Generalizations of the Crossing Lemma*, [arXiv:2509.14074](https://arxiv.org/abs/2509.14074)（2025 综述，27 页；midrange crossing constant $\frac1{27.48}\le c\le\frac{8}{9\pi^2}=0.0900635\ldots$，出处 Pach–Tóth 1997 + PRTT 2006 + CSSW 2020；**综述中不含 $1/8$**）
- Harary & Hill, Proc. Edinb. Math. Soc. II Ser. 13 (1963) 333–338；Moon (1965)（$K_n$ 的 $\operatorname{cr}=n^4/64+O(n^3)$ ⇒ crossing 比值 $\to1/8$，**普适 crossing 常数天花板**的出处）
- Czabarka–Reiswig–Székely–Wang, *Midrange crossing constants for graph classes*, [arXiv:1811.08071](https://arxiv.org/abs/1811.08071)（2018，10 页；**类受限 crossing constant 框架**：PST-class、$C_B$ 存在性、二分图族 $C_B\ge16/289$、Question 3 开放）
- Angelini–Bekos–Kaufmann–Pfister–Ueckerdt, arXiv:1712.09855（2018；二分图 Crossing Lemma 首项常数改进）
- Arroyo–McQuillan–Richter–Salazar–Sullivan, arXiv:2002.02287 / J. Graph Theory 97(3) (2021) 426–440（射影平面 $K_n$ 的 crossing 天花板 $<13/1028$；**证伪 Elkies 猜想**）
- Swanepoel–Valtr, *The unit distance problem on spheres*, in Pach (ed.), Contemp. Math. 342, AMS 2004, 273–279（**任意**半径球面的 $\Omega(n\sqrt{\log n})$ 构造；已知最好上界 $\ll n^{4/3}$）
- Brass (1997) + van Wamelen (2000)：$f_4(n)$ 精确公式
- Clemen–Dumitrescu–Liu, arXiv:2507.19841；Clemen–Liu, arXiv:2609.26801
- 2026 平面反例：OpenAI PDF；Sawin arXiv:2605.20579；Alon 等 arXiv:2605.20695

## 备注

- 报告内的图片使用相对路径 `../图/...`，请保持当前目录结构；单独拷走报告时需同步拷走 `图/`。
- 工作区原始副本仍保留在 `default-workspace/ud4_report/`（报告内图片路径按各自目录结构适配）。
- `ehp_affine_scan.py` 的 `drawing_crossings` 是特定共同仿射图的交叉数，不是精确图 crossing number；Class B 的独立断点 min/max 是多起点启发式搜索结果，不是全局最优证书。
- 随机旋转超可加性、直接归一化路线的反例，以及射影禁图/极值稳定增量引理见研究日志阶段 5；`sphere_upper_bound.py` 中的有限证书是精确实现自检，不替代零测存在性证明。稳定增量仍不足以推出收敛。
- **阶段 11 勘误（2026-12-01）**：阶段 7 的交叉项界漏掉 $m^{1/6}$ 因子，球面 limsup 倍数关系、$(687/100)^{1/3}$ 上界、有限界 $(2^{5/3}+2m^{-1/3})m^{4/3}$ 与“射影收敛 ⇒ 球面收敛”均已撤回；代码中的解析证书只证明 $\Phi(x)\le2^{2/3}$，不证明几何过渡。现行球面严格上界为 $(2^{2/3}+2)(687/400)^{1/3}=4.2961\ldots$（阶段 11.2）。详见研究日志阶段 11 与 `报告/项目诊断与路线建议.md`。
- 旧表 `4150, 57422, 308789` 的原生成代码不在仓库，状态为 `UNVERIFIED_DEFINITION`；M1/M2 仍为 `OPEN`，详见研究日志阶段 4、6、9 与阶段 10。
- 阶段 4 的“Class A/B 是正交图子图、故 \(C_4\)-free”已由 `stage6_certificates.py` 反证；因此 GD 2024 的 \(C_4\)-free crossing 常数 \(6272/114075>1/20\) 虽足以在一般 \(C_4\)-free 图类中推出 M1，但不能用于当前 Class A/B。条件性上界 \(1.0436498500\ldots\)、\(4.1745994001\ldots\) 不是现行定理。
- 二分 \(C_4\)-free 随机诱导子图引理已修正小样本缺口，并通过两侧非对称抽样把无条件主常数优化为 \(16/243>1/20\)；它仍只作用于真正的二分 \(C_4\)-free 图。Class A 的 \(\operatorname{cr}(B(P))\le C\operatorname{cr}(G(P,h))+O(m)\) 反向归约仍开放；阶段 9 进一步证明，即使该桥接以最优 \(C=1-o(1)\) 成立，主情形 \(r=\Theta(m)\) 下仍不足以推出 M1/M2。\(r=o(m)\) 虽能让桥接变强，但 EHP 构造恒有 \(r=m\)，且任何近极值序列都有 \(r=\Theta(m)\)。M1/M2 状态不变。
- 阶段 8 证明 Class A 对有限图普遍：任意有限图 \(H\) 都可通过“基点 + 每条边加入叉积支撑点”嵌入某个 Class A 图；再用避零旋转与高密度 EHP 序列拼接，可使 \(H\) 出现在 \(E/m\to\infty\) 的 Class A 图中。因此 Class A 没有非平凡的有限禁子图或有限禁 minor 列表。精确 \(K_4\) 见证及 \(L=6\) 高密度拼接由 `stage6_certificates.py` 验证；该结果关闭有限禁图路线，但不否证 M1/M2。
- 阶段 10 绕开阶段 9 的关联图光滑化瓶颈：Class A 绘图交叉数可由极线交点参数直接刻画（引理 10.1，`stage6_certificates.py` 的 `class_a_crossing_geometry_certificate()` 在 \(L=2,3,4\) 上与逐边实现一致），并有精确四分解 \(\binom r2=K+V+N_1+N_0\)、\(V=\sum_p\binom{k_p}{2}\)。勘误：\(V/\binom r2\) 随 \(L\) 单调下降（\(0.846\to0.132\)，渐近 \(O(m^{-1/3})\)），不是同阶障碍；真正的量是交叉占比 \(\alpha=K/\binom r2\)。
- 阶段 10.7 的对偶恒等式在 \(r=m\) 时给出 \(c_{\rm eff}=(1-1/m)\alpha/[2(2\beta-m^{-1/3})^3]\to\alpha/(16\beta^3)\)（\(\beta=u/m^{4/3}\)），把 M1/M2 翻译为 \(\alpha\ge0.8\beta^3\) / \(1.6\beta^3\)，揭示 BK 常数 \(25/687\) 恰是 \(\alpha=1,\beta=(687/400)^{1/3}\) 的极端值。由此 M1 蕴含 \(\beta\le1.0772\)、M2 蕴含 \(\beta\le0.8550\)——**恰是它们原本想推出的上界**，故阶段 11 把 M1/M2 重标为 `TARGET_EQUIVALENT_TO_BOUND`，不再作为独立路线。一般 Class A 序列的正确恒等式含 \((r/m)^2\) 因子，近极值序列仅保证 \(r/m\ge0.40\)。原拟的“证明 \(\alpha\le1-\varepsilon\)”路线已在**阶段 12 证伪**：BK 自身给出 \(\alpha\ge(400/687)\beta^3/\rho^2\)，\(\beta\to\beta_{\max}\) 强制 \(\alpha\to1\)，EHP 扫描 \(\alpha\) 随 \(L\) 单调升向 1（L=20 为 0.8246）。阶段 13 进一步证明**任何 \(\alpha\) 上界路线都不能改进 BK 常数**：BK 自身给出 \(\alpha\ge(\beta/\beta_{\max})^3\)，排除 \(\beta=B\) 所需的 \(\alpha\le(B/\beta_{\max})^3\) 恰与之在阈值处反向。同时给出 (10.1) 的显式仿射参数与跨度覆盖刻画（`代码/affine_crossing_criterion.py`）；数值显示球、立方体、各向异性盒的 \(\alpha\) 都趋于 1 而 \(\beta\) 不同，故 \(\alpha\approx1\) 不指向特定构造。阶段 14 进一步证明 improved crossing lemma 路线**循环关闭**：\(\beta\le0.6\) 需 \(c\ge125/432=0.28935\)，是通用 midrange 上界 \(0.09\) 的 3.2 倍、`K_n` 上界 \(1/8\) 的 2.3 倍（后者强制 \(\beta\ge0.794\)）；概率抽样通式 \(c=4A^3/(27B^2)\) 的共线结构不被 \(\operatorname{cr}(G)\) 最小绘图继承（核验脚本 `代码/crossing_constant_barrier.py`）。**现行唯一非循环瓶颈是 Szemerédi–Trotter 锐常数稳定性**；条件性副产品为 \(\rho=r/m\le1-c\Rightarrow\beta\le\beta_{\max}(1-c)^{2/3}\)。
- 阶段 6 的缓慢振荡反例说明：超可加性、\(O(n^{4/3})\) 上界与 \(O(n^{1/3})\) 稳定增量联合起来仍不推出归一化收敛；真实 \(f_{S^2}\)、\(f_{\mathbb{RP}^2}\) 的极限存在性继续为 `OPEN`。
- 立方体构造的渐近常数已严格证明（研究日志阶段 1C）；有限计数和 QMC 仍只作实现核对，不作为渐近证明。
- **阶段 15–16 追加（2026-12-02）**：从头审视后完成文献坐标重定位。经 `pypdf` 提取 Swanepoel 全文（24 页 / 55,320 字符）核对 §1.1 原文：奇数 $d\ge5$ 时确定 $u_d(n)$ 的唯一障碍是 $f(m)$（半径 $1/\sqrt2$ 的 2-球面，$d\ge7$）与 $g(m)$（**任意**半径球面，$d=5$）。**本项目的 $f_{S^2}$ 与 $f$ 是同一函数**——目标从"自选难题"变为"文献公认障碍"。由此产出三项新结果：(i) 奇数维精确归约 $u_d(n)=t_p(n)+f(n/p)+O(n)$（$p=(d-1)/2$，奇数 $d\ge7$），二阶项常数 $=c_{S^2}/p^{4/3}$；(ii) **Erdős–Pach $c_1(d)$ 的首个显式数值下界**（$d=5$ 起 $0.3749454773\ldots$，随 $d$ 按 $p^{-4/3}$ 衰减），文献中从未给出；(iii) **$d=5$ 的独立范围缺口**——Swanepoel Theorem 21 中 $d=5$ 时 $\Sigma_1$ 半径 $r_1$ 自由（只须 $r_1^2+r_2^2=1$），而 $d\ge7$ 强制 $1/\sqrt2$，故 $f(\cdot)$ 不决定 $u_5(n)$；任意外部半径球面的单位距离条件为 $x\cdot y=r^2-\tfrac12$，$r=1/\sqrt2$（内积为 0）是 EHP 整数构造唯一可用情形。核验脚本：`代码/odd_dimension_reduction.py`、`代码/alternative_routes.py`；评审报告：`报告/从头审视_另辟蹊径_路线评审.md`。
- **Tóth midrange 上界 $0.09$ 已核实（阶段 17 结项）**：精确值为 $\frac{8}{9\pi^2}=0.0900635\ldots$，出处链 = Pach–Tóth (1997) 的 $n\times\sqrt n$ 点阵阈值构造（原积分有误，PRTT 2006 修正）+ Czabarka–Singgih–Székely–Wang (2020) 的球面随机点测地线构造；Tóth 综述把"$c$ 是否恰为 $\frac8{9\pi^2}$"列为**开放问题**。**综述中不含 $1/8$**；$1/8$ 出自 Harary–Hill (1963) + Moon (1965) 的 $K_n$ 结果。阶段 14 的"通用常数微调无用"结论不变，但**论证链条已在阶段 17 重写**（见下条）。
- **阶段 17 追加（2026-12-02 晚）**：三处修订/纠正。(i) **图类纠正**：阶段 3 承载 crossing lemma 的图是**射影极性线路径图**（同极性线上相邻点连边），**不是** `stage6_certificates.py` 核对的正交图；`代码/selfpolar_path_graph.py` 给出 8 点显式 $C_4$ 见证与 6 点三角形见证，证明它含 $C_4$ 且不总二分，故引理 4.8.1 的 $16/243$ 与二分图 midrange 的 $16/289$ **不能**搬到阶段 3（随机点集实验显示 $C_4$ 是特殊构型，非普遍）。(ii) **范畴修订**：阶段 14 的"逻辑等价于目标"判定混用了普适常数与类受限常数——普适上界约束**所有图**，而 $c_{\mathcal B}\ge c_{\rm univ}$ 意味着类常数**可以**大于 $1/8$；CRSW 2018 的 PST-class 框架（$C_B$ 存在性、Question 3 开放）证实这一点。该路线标签改为 `CLOSED_QUANTITATIVELY_STAGE_14 / REOPENED_CATEGORICALLY_STAGE_17`（结论保留、论证重写），并派生出形式上非循环的子目标"证明该图族类受限常数 $>1/8$"。(iii) **$d=5$ 缺口升级**：新证精确结构定理 $r<1/\sqrt3\Rightarrow u_r(m)\le\lfloor m/2\rfloor$（Gram 矩阵半正定），自由半径只需关注 $r\in[1/\sqrt3,1]$；文献核实显示除 $r=1/\sqrt2$ 外**没有任何半径有 $\Omega(m^{4/3})$ 构造**（其余仅 $\Omega(m\sqrt{\log m})$，Swanepoel–Valtr 2004），故 $d=5$ 归约为「其他半径的 $m^{4/3}$ 构造」或「半径刚性」二选一；`代码/sphere_radius_scan.py` 完成数值首轮（$c=0$ 处优化器逐点复现 EHP 计数且无法改进，其余半径仅 $\approx m$ 条边；**不构成** $u_r=O(m)$ 的证明）。新增文件：`代码/selfpolar_path_graph.py`、`代码/sphere_radius_scan.py`、`数据/sphere_radius_scan.json`；研究日志新增阶段 17。
