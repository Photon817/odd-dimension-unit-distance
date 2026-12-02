# 四维单位距离猜想 · 资料包

**整理日期**：2026-12-02　**主题**：四维及以上的单位距离问题 $f_d(n)$ —— 现状、证明思路、AI4Math 路线
**当前阶段**：阶段 18（最新）。**阶段 18 撤销了阶段 11 对球面上界的降级**：球面常数已被**完全归约**到射影常数，且阶段 7 的数值 $(687/100)^{1/3}$ 被重新严格证明。阶段 11–18 的结论覆盖阶段 0–10，冲突处以新阶段为准。

---

## 一句话结论

四维已完全解决（Brass–van Wamelen 精确公式），$d\ge4$ 的首项是定理（Lenz 构造 + Erdős–Stone），偶数维已精确。**奇数维的 $n^{4/3}$ 项阶已定，但常数未知**——这是本项目唯一的主战场。

本项目的目标函数 $f_{S^2}(m)$（半径 $1/\sqrt2$ 球面上的单位距离数）**就是** Swanepoel (2009) §1.1 指认的、卡住奇数维 $u_d(n)$ 的已知唯一障碍 $f(m)$。由此得到奇数维精确归约 $u_d(n)=t_p(n)+f(n/p)+O(n)$（$p=(d-1)/2$，奇数 $d\ge7$），二阶项常数 $=c_{S^2}/p^{4/3}$，以及**文献中从未出现的 Erdős–Pach $c_1(d)$ 显式数值下界**。

阶段 11–17 清除了此前全部"亮点结论"中的结构性问题：阶段 10.7 的 M1/M2 被证明与目标上界逻辑等价、阶段 12–13 的 $\alpha$ 路线被证伪、阶段 14 的"循环关闭"判定被范畴修订。**阶段 18 进一步撤销了阶段 11 对球面常数的降级**：用"取 $T$ 的一半"的平均论证（定理 B）重新证明
$$\limsup_m\frac{f_{S^2}(m)}{m^{4/3}}=2^{2/3}\limsup_r\frac{f_{\mathbb{RP}^2}(r)}{r^{4/3}}\le\left(\frac{687}{100}\right)^{1/3}=1.9010151547\ldots,$$
并据此证出"射影收敛 ⇒ 球面收敛"（$c_{S^2}=2^{2/3}c_{\mathbb{RP}^2}$）。**球面常数不再是独立问题，全部剩余常数问题压缩到唯一的射影常数 $c_{\mathbb{RP}^2}\in[0.5952,1.1976]$。** 详见 `报告/阶段18_常数清账_证明与边界.md`。

---

## 当前状态总表

### 数值边界（$f_{S^2}(m)=$ 球面单位距离数，$f_{\mathbb{RP}^2}(r)=$ 射影方向数）

| 量 | 严格区间 | 状态 |
|---|---|---|
| $f_{S^2}$ 构造下界 | $\ge 0.9448033988195195\ldots$ | **PROVED**（EHP + 对径倍增） |
| $f_{S^2}$ 构造下界（射影方向版） | $\ge 0.5951888450924668\ldots$ | PROVED（球）；立方体 $0.5886668702935754\ldots$ 较弱 |
| $f_{\mathbb{RP}^2}$ 上界 | $\le (687/400)^{1/3}=1.197564504757639\ldots$ | **PROVED**（BK 2024 + 极线路径图） |
| $f_{S^2}$ 上界 | $\le (687/100)^{1/3}=1.901015154652052\ldots$ | **PROVED（阶段 18 定理 C；阶段 7 数值正确、阶段 11 降级已撤销）** |
| 球面/射影 limsup 倍数关系 | $\limsup_{S^2}=2^{2/3}\limsup_{\mathbb{RP}^2}$ | **PROVED（阶段 18 定理 D）** |
| 射影收敛 ⇒ 球面收敛 | $c_{S^2}=2^{2/3}c_{\mathbb{RP}^2}$ | **PROVED（阶段 18 推论 D.1）** |
| 球面有限界 | $\le 4m^{4/3}+O(1)$；渐近 $2^{5/3}m^{4/3}+o$ | **PROVED（阶段 18 定理 F.3；旧界 $8m^{4/3}$）** |
| $f_{S^2}$ 归一化极限存在性 | — | **OPEN（射影极限存在 ⇒ 它存在；反向未证）** |
| $f_{\mathbb{RP}^2}$ 归一化极限存在性 | — | **OPEN（唯一剩余的常数存在性问题）** |

### 奇数维 Erdős–Pach 常数的显式界（**新结果，文献未给**）

| $d$ | 5 | 7 | 9 | 11 | 13 | 15 |
|---|---|---|---|---|---|---|
| $c_1(d)\ \ge$ | 0.3749454773 | 0.2183633629 | 0.1487972113 | 0.1105048759 | 0.0866575580 | 0.0705576423 |
| $c_2(d)\ \le$ | 0.7544183641 | 0.4393634301 | 0.2993911262 | 0.2223440813 | 0.1743614928 | 0.1419672574 |

（随 $d$ 按 $p^{-4/3}$ 衰减，$p=(d-1)/2$。$c_1$ 无条件；$c_2$ 依赖 Swanepoel 稳定性归约。$d=5$ 行仅为形式对照：其球面块应换成任意半径的 $g(m)$。）

### 路线状态

| 路线 | 状态 | 依据 |
|---|---|---|
| 有限禁图 / 禁 minor | **已证不存在** | 阶段 8：Class A 对有限图普遍 |
| Class A 的 $C_4$-free 前提 | **已证伪** | 阶段 6 反例（`stage6_certificates.py`） |
| $\alpha\le1-\varepsilon$ | **已证伪** | 阶段 12：BK 自身强制 $\alpha\to1$ |
| 任何 $\alpha$ 上界改进 BK | **结构性循环** | 阶段 13：引理 13.2 |
| improved crossing lemma | **数量级关闭 / 范畴重开** | 阶段 14 定量关闭（$\beta\le0.6$ 需 $c\ge125/432=0.2894$，比已知最大类常数下界 $16/289$ 大 5.2 倍）；阶段 17 修正其"逻辑等价"判定 |
| 超可加 + 多项式上界 ⇒ 收敛 | **已证否** | 阶段 5–6 两个显式反例 |
| 球面重数损失消除 | **已解决（PROVED）** | 阶段 18 定理 B/D：$\limsup_{S^2}=2^{2/3}\limsup_{\mathbb{RP}^2}$，无额外损失；阶段 11 的撤回仅针对阶段 7 的错误证明 |
| 球面常数独立问题 | **已归约（PROVED）** | 阶段 18：$c_{S^2}=2^{2/3}c_{\mathbb{RP}^2}$；剩下的只是射影常数 |
| $d=5$ 自由半径 | **归约为二选一** | 阶段 17–18：$r\in[1/\sqrt3,1]$；其他半径的 $m^{4/3}$ 构造 / 半径刚性 |
| **射影常数 $c_{\mathbb{RP}^2}$ 的锐值** | **OPEN（唯一非循环瓶颈）** | 区间 $[0.5952,1.1976]$ |
| **射影归一化极限存在性** | **OPEN（唯一剩余的常数存在性问题）** | 超可加 + 稳定增量不足（阶段 5–6） |
| 类受限 crossing 常数 $>8/(9\pi^2)$ | **OPEN（新派生）** | 阶段 18 命题 G/G.2：阶段 3 属 midrange，相关天花板是 $8/(9\pi^2)$；本图族窗口 $[25/687,\,0.2964]$（上界 = EHP 自身绘图），目标 $0.2894$ 是上界的 $97.6\%$；CRSW Q3 特例 |

---

## 目录

```
奇数维单位距离猜想/
├── README.md              # 本文件：入口与状态总表
├── claims_ledger.csv      # 48 条声明台账（claim_id, statement, status, evidence_path, verification_method）
├── 报告/
│   ├── 四维及以上单位距离_深度研究报告.md   # 主报告（约 2.7 万字）：现状 + 证明思路 + AI4Math 路线
│   ├── 阶段18_常数清账_证明与边界.md      # 阶段 18：球面常数的严格证明 + 开放项定位（核心新证明）
│   ├── 球面常数_研究日志.md                 # 阶段 0–18 完整思维链（含阶段索引表）
│   ├── 项目诊断与路线建议.md                 # 自查诊断（勘误、路线重排、执行记录）
│   └── 从头审视_另辟蹊径_路线评审.md        # 阶段 15–17：文献坐标重定位 + 三条迁移路线判定
├── 图/
│   ├── fig_phase.png    # d=4 相变：首项常数随维数
│   ├── fig_lenz.png     # Lenz 构造：正交圆 / 球
│   └── fig_ehp.png      # EHP 整数方向构造的常数
├── 代码/                  # 15 个脚本，见下方「代码 → 阶段对照」；均含 --json 机读输出
└── 数据/                  # 8 个机读结果 JSON
```

### 代码 → 阶段对照

| 脚本 | 阶段 | 作用 |
|---|---|---|
| `ehp_probe.py` | 1A | 射影方向 / 对径倍增球面点集的精确计数 |
| `ehp_affine_scan.py` | 1B, 4 | Class A/B 路径图、旧表取证、随机仿射图扫描 |
| `ehp_asymptotic.py` | 1B, 1C | 球 / 立方体严格渐近常数与有理区间证书 |
| `ehp_shapes.py` | 1C | 一般凸体 / 长方体形状的 QMC 探针 |
| `sphere_upper_bound.py` | 3, 11 | $\mathbb{RP}^2$ 极性归约、严格有理区间证书、标度回归自检 |
| `stage6_certificates.py` | 6–10 | $C_4$ 反例、Class A 交叉公式、稳定增量反例 |
| `alpha_bk_barrier.py` | 12 | $\alpha\le1-\varepsilon$ 路线证伪 |
| `affine_crossing_criterion.py` | 13 | (10.1) 仿射参数化与 $\alpha$ 数值 |
| `crossing_constant_barrier.py` | 14 | crossing 常数通式 $c=4A^3/(27B^2)$ 与循环性判定 |
| `odd_dimension_reduction.py` | 15–16 | 奇数维归约、$c_1(d)$ 显式下界、$d=5$ 缺口定位 |
| `alternative_routes.py` | 15 | 三条迁移路线可行性核验（文献坐标 / CEGSW / 敏感度） |
| `selfpolar_path_graph.py` | 17 | 射影极性线路径图 $G$ 的图类结构（$C_4$ / diamond / $K_4$ / 二分性） |
| `sphere_radius_scan.py` | 17 | $d=5$ 任意半径扫描（结构定理 / EHP 计数 / 启发式） |
| `stage18_constants.py` | 18 | **球面常数的半集平均证明**、$c_{S^2}=2^{2/3}c_{\mathbb{RP}^2}$、最优分拆、$c_1/c_2$ 表、crossing 范畴更正、$d=5$ Gram/秩 |
| `make_figs.py` | — | 重绘三张图 |

---

## 阅读顺序

**速览（30 分钟）**
1. 本文件 §状态总表 —— 全部数值边界与路线状态
2. 主报告 **§0 摘要**（六句话）与 **§2 定理清单**（按维数查表）

**深入（半天）**
3. `报告/阶段18_常数清账_证明与边界.md` —— **球面常数的完整证明**（定理 B 半集平均：两行核心论证）与开放项定位
4. 主报告 **§4「最后一程」** —— 球面 / 射影的精确口径、liminf–limsup 区间、开放项
5. `报告/从头审视_另辟蹊径_路线评审.md` §0 一页纸结论 —— 三条迁移路线判定
6. `报告/项目诊断与路线建议.md` §2 关键发现 —— 三处结构性错误的完整复核

**史料（按需）**
7. `报告/球面常数_研究日志.md` —— 阶段 0–18 的完整推理链，含每个失败路线的证伪过程

---

## 复现

在资料包根目录运行。

**阶段 18（最新，仅标准库）**
```bash
python3 代码/stage18_constants.py             # 球面 limsup 证明、倍数关系、最优分拆、c1/c2 表、crossing 范畴、d=5 Gram
python3 代码/stage18_constants.py --json > 数据/stage18_constants.json
```

**核心构造与严格常数**
```bash
python3 代码/ehp_probe.py --shape ball       # 球构造：射影方向版本，L=4..20 精确计数
python3 代码/ehp_probe.py --shape ball --antipodal # 对径倍增后的球面点集版本
python3 代码/ehp_probe.py --shape ball --json > 数据/ehp_ball_results.json
python3 代码/ehp_probe.py --shape cube --json > 数据/ehp_results.json
python3 代码/ehp_asymptotic.py --check-lattice --check-counts # 统一误差账本 + 严格区间 + Möbius 计数核对
python3 代码/ehp_shapes.py --power 20         # 一般凸体归一化与形状 QMC 探针
```

**上界证书与路线判定**
```bash
python3 代码/sphere_upper_bound.py           # 双版本上界、有限界与旋转证书
python3 代码/sphere_upper_bound.py --json    # 机读证书
python3 代码/stage6_certificates.py           # C4 反例、Class A 直接几何交叉公式、稳定增量反例
python3 代码/stage6_certificates.py --skip-sampling # 只跑精确证书
python3 代码/alpha_bk_barrier.py             # 阶段 12：α≤1−ε 路线证伪
python3 代码/affine_crossing_criterion.py    # 阶段 13：(10.1) 仿射参数化与 α 数值
python3 代码/crossing_constant_barrier.py    # 阶段 14：crossing 常数通式与循环性判定
```

**阶段 15–17**
```bash
python3 代码/odd_dimension_reduction.py       # 奇数维归约 u_d(n)=t_p(n)+f(n/p)+O(n) 与 c₁(d) 显式下界
python3 代码/odd_dimension_reduction.py --json > 数据/odd_dimension_reduction.json
python3 代码/alternative_routes.py            # 三条迁移路线可行性核验
python3 代码/selfpolar_path_graph.py          # 阶段 3 图 G 的 C₄ / diamond / K₄ / 二分性
python3 代码/selfpolar_path_graph.py --json
python3 代码/sphere_radius_scan.py            # 阶段 17：d=5 任意半径扫描
python3 代码/sphere_radius_scan.py --json > 数据/sphere_radius_scan.json
python3 代码/make_figs.py                     # 图片写到 图/
```

**依赖**：Python 3 + NumPy；`ehp_shapes.py` 另需 SciPy；`make_figs.py` 另需 matplotlib。
仅依赖标准库：`ehp_asymptotic.py`、`sphere_upper_bound.py`、`stage6_certificates.py`、`odd_dimension_reduction.py`、`alternative_routes.py`、`selfpolar_path_graph.py`、`stage18_constants.py`。
另需 NumPy：`ehp_probe.py`、`ehp_affine_scan.py`、`alpha_bk_barrier.py`、`affine_crossing_criterion.py`、`crossing_constant_barrier.py`、`sphere_radius_scan.py`。

---

## 关键文献

**主锚点**
- Swanepoel, *Unit distances and diameters in Euclidean spaces*, arXiv:0707.0213 / Discrete Comput. Geom. 41 (2009) 1–27 —— **奇数维障碍 $f(m)$/$g(m)$ 的原始陈述在 §1.1**，阶段 15–16 的一手依据
- Erdős–Pach, *Variations on the theme of repeated distances*, Combinatorica 10 (1990) —— 奇数维 $n^{4/3}$ 项阶的来源；只陈述"存在 $c_1(d),c_2(d)>0$"，未给显式常数
- Erdős–Hickerson–Pach, *A problem of Leo Moser about repeated distances on the sphere*, Amer. Math. Mon. 96 (1989) 569–575 —— 球面 $\Theta(m^{4/3})$ 构造
- Erdős Problem #1085（高维总览）、#605（球面）：<https://www.erdosproblems.com/1085>

**上界工具**
- Clarkson–Edelsbrunner–Guibas–Sharir–Welzl, *Combinatorial complexity bounds for arrangements of curves and spheres*, Discrete Comput. Geom. 5 (1990) 99–160 —— 球面 $O(m^{4/3})$ 上界（路线 B 的来源）
- Büngener–Kaufmann, *Improving the Crossing Lemma by Characterizing Dense 2-Planar and 3-Planar Graphs*, [arXiv:2409.01733](https://arxiv.org/abs/2409.01733) —— 现行球面上界依赖此定理（$25/687$）
- Bekos–Bose–Büngener–Dujmović–Hoffmann–Kaufmann–Morin–Odak–Weinberger, *On k-Planar Graphs Without Short Cycles*, GD 2024, [arXiv:2408.16085](https://arxiv.org/abs/2408.16085) —— $C_4$-free crossing 常数；**不适用于当前 Class A 图**
- Ackerman, *On topological graphs with at most four crossings per edge*, Computational Geometry 85 (2019), 101574 —— 较弱基线 $(29/16)^{1/3}$
- Dowden, *Extremal $C_4$-free/$C_5$-free planar graphs*, [arXiv:1512.04385](https://arxiv.org/abs/1512.04385)

**crossing 常数（阶段 17 新增；阶段 18 范畴更正）**
- Tóth, *Generalizations of the Crossing Lemma*, [arXiv:2509.14074](https://arxiv.org/abs/2509.14074) —— 2025 综述，27 页；midrange 常数 $\frac1{27.48}\le c\le\frac{8}{9\pi^2}=0.0900635\ldots$（Pach–Tóth 1997 + PRTT 2006 + CSSW 2020）；综述把"$c$ 是否恰为 $\frac8{9\pi^2}$"列为开放问题；**综述中不含 $1/8$**
- Harary & Hill, Proc. Edinb. Math. Soc. II Ser. 13 (1963) 333–338；Moon (1965) —— $K_n$ 的 $\operatorname{cr}=n^4/64+O(n^3)$ ⇒ 比值 $\to1/8$；**这是 dense 区间（$e=\Theta(n^2)$）的天花板**。阶段 3 的 $E=\Theta(m^{4/3})$ 属 midrange，相关天花板是 $8/(9\pi^2)$，不是 $1/8$（阶段 18 命题 G）。
- Czabarka–Reiswig–Székely–Wang, *Midrange crossing constants for graph classes*, [arXiv:1811.08071](https://arxiv.org/abs/1811.08071) —— 2018，10 页；**类受限 crossing constant 框架**：PST-class、$C_B$ 存在性、二分图族 $C_B\ge16/289>1/27.48$、Question 3 开放
- Angelini–Bekos–Kaufmann–Pfister–Ueckerdt, arXiv:1712.09855 —— 二分图 Crossing Lemma 首项常数改进
- Arroyo–McQuillan–Richter–Salazar–Sullivan, arXiv:2002.02287 / J. Graph Theory 97(3) (2021) 426–440 —— 射影平面 $K_n$ 的 crossing 天花板 $<13/1028$；**证伪 Elkies 猜想**

**其他**
- Swanepoel–Valtr, *The unit distance problem on spheres*, in Pach (ed.), Contemp. Math. 342, AMS 2004, 273–279 —— **任意**半径球面的 $\Omega(n\sqrt{\log n})$ 构造；已知最好上界 $\ll n^{4/3}$
- Brass (1997) + van Wamelen (2000) —— $f_4(n)$ 精确公式
- Székely, *Crossing numbers and hard Erdős problems in discrete geometry*, Combin. Probab. Comput. 6 (1997) 353–358
- Pach–Radoičić–Tardos–Tóth (1999)、Pach–Tóth (2002) —— ST 锐常数 $2.5$ 与 $0.42$ 反例门槛
- Clemen–Dumitrescu–Liu, arXiv:2507.19841；Clemen–Liu, arXiv:2609.26801 —— $k=2$ 空白（项目靶点 E）
- 2026 平面反例：OpenAI PDF；Sawin arXiv:2605.20579；Alon 等 arXiv:2605.20695

---

## 备注

### 勘误与状态更正（按时间倒序）

| 阶段 | 更正内容 |
|---|---|
| **18** | **球面常数终局**——用半集平均引理（取 $T$ 的 $\lfloor b/2\rfloor$ 子集，$a+\lfloor b/2\rfloor=\lfloor m/2\rfloor$）重新证明 $\limsup_m f_{S^2}(m)/m^{4/3}\le(687/100)^{1/3}=1.9010151547\ldots$，并得到精确倍数关系 $\limsup_{S^2}=2^{2/3}\limsup_{\mathbb{RP}^2}$ 与 $c_{S^2}=2^{2/3}c_{\mathbb{RP}^2}$。<br>**撤销阶段 11 的降级**：阶段 11 指出阶段 7 的 D–T 交叉项证明有 $m^{1/6}$ 标度错误（正确），但由此撤回**数值** $(687/100)^{1/3}$ 过宽；数值正确，阶段 18 用不同证明救回。<br>**最优分拆**：$m^*=n/p+O(n^{1/3})$，二阶项常数仍恰为 $c_{S^2}/p^{4/3}$。<br>**crossing 范畴更正**：阶段 3 属 midrange，相关天花板是 $8/(9\pi^2)$ 而非 $1/8$。<br>**$c_2$ 表更新**：$c_2(d)\le1.9010151547/p^{4/3}$。 |
| **17** | **图类纠正**——阶段 3 承载 crossing lemma 的图是**射影极性线路径图**（同极性线上相邻点连边），不是 `stage6_certificates.py` 核对的正交图。8 点显式 $C_4$ 见证 + 6 点三角形见证 ⇒ $G$ 含 $C_4$ 且不总二分，故引理 4.8.1 的 $16/243$ 与二分图 midrange 的 $16/289$ **不能**搬到阶段 3（随机实验显示 $C_4$ 是特殊构型，非普遍）。<br>**范畴修订**——阶段 14 的"逻辑等价于目标"判定混用了普适常数与类受限常数；普适上界约束**所有图**，而阶段 3 需要**特定图类**的常数。路线标签改为 `CLOSED_QUANTITATIVELY_STAGE_14 / REOPENED_CATEGORICALLY_STAGE_17`。<br>**$d=5$ 缺口升级**——新证 $r<1/\sqrt3\Rightarrow u_r(m)\le\lfloor m/2\rfloor$（Gram 半正定），自由半径只需关注 $r\in[1/\sqrt3,1]$；文献核实显示除 $r=1/\sqrt2$ 外**无任何半径的 $\Omega(m^{4/3})$ 构造**，故 $d=5$ 归约为二选一。 |
| **15–16** | **目标重定位**——项目目标即 Swanepoel §1.1 的文献障碍 $f(m)$。产出三项新结果：奇数维精确归约 $u_d(n)=t_p(n)+f(n/p)+O(n)$；$c_1(d)$ 的首个显式数值下界；**$d=5$ 独立范围缺口**（$d\ge7$ 强制半径 $1/\sqrt2$，$d=5$ 半径自由）。 |
| **11** | **阶段 7 勘误**——阶段 7 的 D–T 交叉项估计 $B\le b\sqrt a+a$ 确有 $m^{1/6}$ 标度错误，代码中的解析证书只证明 $\Phi(x)\le2^{2/3}$，**不证明几何过渡**；据此撤回阶段 7 的**证明**是对的。但**数值** $(687/100)^{1/3}$ 已被阶段 18 用半集平均重新证明；因此阶段 11 的降级（改为 $4.2961\ldots$）**在阶段 18 被撤销**。 |
| **10.7** | **M1/M2 重分类**为 `TARGET_EQUIVALENT_TO_BOUND`——对偶恒等式 $c_{\rm eff}=\alpha(r/m)^2(1-1/r)/[2(2\beta-r/m^{4/3})^3]$ 显示 M1 ⇒ $\beta\le1.0772$、M2 ⇒ $\beta\le0.8550$，**恰是它们本来想推出的上界**，不能当独立跳板。BK 常数 $25/687$ 恰是 $\alpha=1,\beta=(687/400)^{1/3}$ 的极端值。条件性副产品：$\rho=r/m\le1-c\Rightarrow\beta\le\beta_{\max}(1-c)^{2/3}$。 |
| **6 / 8 / 9** | 阶段 6 反证 Class A 的 $C_4$-free；阶段 8 证明 Class A 对有限图普遍（关闭有限禁图路线）；阶段 9 证明即使桥接以最优 $C=1-o(1)$ 成立，主情形 $r=\Theta(m)$ 下仍不足以推出 M1/M2。 |

### 术语口径

- **必须区分射影方向数 $r$ 与真正球面点数 $m$**。EHP 球构造的射影方向比值 $0.5951888450924668\ldots$；把每个方向同时换成 $p,-p$ 后，球面点集构造比值 $0.9448033988195195\ldots$。球面点集投影后每个方向重数为 $1$ 或 $2$。
- 上述数值都是 **limsup/liminf 结论**，不是"已存在极限的等式"；阶段 18 已证二者的 **limsup 精确相等**（$2^{2/3}$ 倍）。
- $d=5$ 时任意外部半径球面 $S^2(r)$ 上 $|x-y|=1\iff x\cdot y=r^2-\tfrac12$；$r=1/\sqrt2$（内积 $0$，正交）是 EHP 整数构造**唯一**可用情形。
- 立方体严格值 $0.5886668702935754\ldots$ 是**射影方向版本**，统一逐点误差引理已在阶段 1C 封口；它不是当前最优下界。

### 工程注意

- 报告内的图片使用相对路径 `../图/...`，请保持当前目录结构；单独拷走报告时需同步拷走 `图/`。
- `ehp_affine_scan.py` 的 `drawing_crossings` 是特定共同仿射图的交叉数，**不是**精确图 crossing number；Class B 的独立断点 min/max 是多起点启发式搜索结果，不是全局最优证书。
- `sphere_upper_bound.py` 中的有限证书是精确实现自检，不替代零测存在性证明；其 `corrected_sphere_bound()` 的 $4.2961$ 已被阶段 18 的 $1.9010$ 取代（函数保留作历史对照）。
- `sphere_radius_scan.py` 在 $c\ne0$ 处只找到 $\approx m$ 条边，这**不构成** $u_r(m)=O(m)$ 的证明，只是"该移动类下找不到 $m^{4/3}$ 结构"的证据。
- 旧表 `4150, 57422, 308789` 的原生成代码不在仓库，状态 `UNVERIFIED_DEFINITION`；M1/M2 仍为 `OPEN`（详见研究日志阶段 4、6、9、10）。
- 阶段 10.7 的对偶恒等式在 $r=m$ 时给出 $c_{\rm eff}\to\alpha/(16\beta^3)$（$\beta=u/m^{4/3}$）；一般 Class A 序列含 $(r/m)^2$ 因子，近极值序列仅保证 $r/m\ge0.40$。
- 阶段 10 的 $V/\binom r2$ 随 $L$ 单调下降（$0.846\to0.132$，渐近 $O(m^{-1/3})$），**不是**同阶障碍；真正的量是交叉占比 $\alpha=K/\binom r2$。
- 随机旋转超可加性、直接归一化路线的反例、射影禁图 / 极值稳定增量引理见研究日志阶段 5。
- 立方体构造的渐近常数已严格证明（阶段 1C）；有限计数和 QMC 仍只作实现核对，不作为渐近证明。

### 仍未解决

阶段 18 之后，与**球面常数**有关的证明已全部完成。真正剩下的开放问题只有三个，且都是文献级问题（不是本项目遗留的证明缺口）：

1. **射影常数 $c_{\mathbb{RP}^2}$ 的锐值**——区间 $[0.5951888451\ldots,1.1975645048\ldots]$；等价地，自极性锐稳定性（主线 3）。直接形式是自极性 ST 锐常数 $C_{\rm sp}\le1.2$（$\beta=C_{\rm sp}/2$）；阶段 18 命题 I 证明二阶矩/KST 路线只能到 $r^{3/2}$，必须使用 Gram 矩阵秩 3 的代数结构（详见报告 §10.5）。由 $c_{S^2}=2^{2/3}c_{\mathbb{RP}^2}$，这一条同时决定球面常数。
2. **射影归一化极限的存在性**——超可加 + 多项式上界 + $O(n^{1/3})$ 稳定增量均不足（阶段 5–6 显式反例）；需要几何刚性。
3. **$d=5$ 自由半径**——$r\in[1/\sqrt3,1]$；其他半径的 $m^{4/3}$ 构造，或 $r=1/\sqrt2$ 的半径刚性（$g=f$ 常数意义）。

以及与上三者相关的两个派生问题：

4. **类受限 crossing 常数 $>8/(9\pi^2)$**——CRSW 2018 Question 3 的特例，几乎无人研究；阶段 18 已把比较基准从 $1/8$ 更正为 $8/(9\pi^2)$，并给出本图族的定量窗口 $C_{\mathcal B}\in[25/687,\,0.2964]$（上界 = EHP 自身绘图），目标 $0.2894$ 是上界的 $97.6\%$。**注意**：这迫使路线依赖命题「$\operatorname{cr}(G_{\rm EHP})\sim\frac12r^2$」（EHP 绘图渐近 crossing-最优），而后者是 **Harary–Hill 型的 OPEN 问题**（报告命题 G.3，本轮未证）；现有下界仅 $\approx0.0614r^2$。
5. **$d=5$ 与 $d\ge7$ 的 $c(d)$ 极限存在性**——$d\ge7$ 已由 $c(d)=2^{2/3}c_{\mathbb{RP}^2}/p^{4/3}$ 归约到第 2 条；$d=5$ 依赖第 3 条。小 $m$ SOS 证书、Lean 形式化仍可作为工程目标。
