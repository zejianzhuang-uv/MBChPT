# MBChPT

SU(3) 手征微扰论中介子–重子散射 $MB\to MB$ 的 Mathematica 包：从拉氏量推导费曼规则、顶点因子和分波振幅。

- 第 1–6 节：**从原始拉氏量到 $2\to2$ 散射所需的拉氏量**（推导见 `Lagrangian/MB_Lag.nb`，程序见 `Kernel/Lagrangian/`）
- 第 7–11 节：**用法**

## 1. 原始拉氏量

采用 Lu 等人的形式 [1]。$\langle\cdots\rangle$ 是味空间的迹，$[A,B]_\pm$ 中 $D$ 对应反对易子 $\{\,,\}$，$F$ 对应对易子 $[\,,]$。

**领头阶（LO）**

$$
\mathcal L^{(1)}=\langle\bar B(i\gamma^\mu D_\mu-m_0)B\rangle+\frac{D/F}{2}\langle\bar B\gamma^\mu\gamma_5[u_\mu,B]_\pm\rangle
$$

**次领头阶（NLO）**，与散射有关的 14 项

$$
\begin{aligned}
\mathcal L^{(2)}={}& b_0\langle\bar BB\rangle\langle\chi_+\rangle+b_D\langle\bar B\{\chi_+,B\}\rangle+b_F\langle\bar B[\chi_+,B]\rangle\\
&+b_1\langle\bar B[u^\mu,[u_\mu,B]]\rangle+b_2\langle\bar B\{u^\mu,\{u_\mu,B\}\}\rangle+b_3\langle\bar B\{u^\mu,[u_\mu,B]\}\rangle+b_4\langle\bar BB\rangle\langle u^\mu u_\mu\rangle\\
&+ib_5\left(\langle\bar B[u^\mu,[u^\nu,\gamma_\mu D_\nu B]]\rangle-\langle\bar B\overleftarrow D_\nu[u^\nu,[u^\mu,\gamma_\mu B]]\rangle\right)\\
&+ib_6\left(\langle\bar B[u^\mu,\{u^\nu,\gamma_\mu D_\nu B\}]\rangle-\langle\bar B\overleftarrow D_\nu\{u^\nu,[u^\mu,\gamma_\mu B]\}\rangle\right)\\
&+ib_7\left(\langle\bar B\{u^\mu,\{u^\nu,\gamma_\mu D_\nu B\}\}\rangle-\langle\bar B\overleftarrow D_\nu\{u^\nu,\{u^\mu,\gamma_\mu B\}\}\rangle\right)\\
&+ib_8\left(\langle\bar B\gamma_\mu D_\nu B\rangle-\langle\bar B\overleftarrow D_\nu\gamma_\mu B\rangle\right)\langle u^\mu u^\nu\rangle\\
&+ic_1\langle\bar B\{[u^\mu,u^\nu],\sigma_{\mu\nu}B\}\rangle+ic_2\langle\bar B[[u^\mu,u^\nu],\sigma_{\mu\nu}B]\rangle+ic_3\langle\bar Bu^\mu\rangle\langle u^\nu\sigma_{\mu\nu}B\rangle
\end{aligned}
$$

其中 $\sigma_{\mu\nu}=\frac i2[\gamma_\mu,\gamma_\nu]$。$D_\nu B$ 是作用在 $B$ 上的协变导数，$\bar B\overleftarrow D_\nu$ 是作用在 $\bar B$ 上的协变导数：

$$
D_\nu B=\partial_\nu B+[\Gamma_\nu,B],\qquad \bar B\overleftarrow D_\nu=\partial_\nu\bar B+[\Gamma_\nu,\bar B]
$$

**基本量**

$$
u=\exp\left(\frac{i\phi}{\sqrt2 f}\right),\quad
u_\mu=i\left(u^\dagger\partial_\mu u-u\,\partial_\mu u^\dagger\right),\quad
\Gamma_\mu=\frac12\left(u^\dagger\partial_\mu u+u\,\partial_\mu u^\dagger\right),\quad
\chi_+=u^\dagger\chi u^\dagger+u\chi u
$$

$\chi=\mathrm{diag}(m_\pi^2,\,m_\pi^2,\,2m_K^2-m_\pi^2)$。介子矩阵

$$
\phi=\begin{pmatrix}\frac{\pi^0}{\sqrt2}+\frac{\eta}{\sqrt6}&\pi^+&K^+\\ \pi^-&-\frac{\pi^0}{\sqrt2}+\frac{\eta}{\sqrt6}&K^0\\ K^-&\bar K^0&-\frac{2}{\sqrt6}\eta\end{pmatrix}
$$

它不含整体的 $\sqrt2$，即 $\phi_{\text{文献 [1]}}=\sqrt2\,\phi_{\text{本包}}$。重子矩阵与文献 [1] 相同，见 `Models/particle.fr`。

## 2. 按介子场展开

$$
u_\mu=-\frac{\sqrt2}{f}\partial_\mu\phi+O(\phi^3),\qquad
\Gamma_\mu=\frac{1}{4f^2}[\phi,\partial_\mu\phi]+O(\phi^4),\qquad
\chi_+=2\chi-\frac{1}{2f^2}\{\phi,\{\phi,\chi\}\}+O(\phi^4)
$$

每个介子场带一个 $1/f$。树图的 $MB\to MB$ 有两个外部介子，因此：

- **接触项**（WT 和全部 NLO）只需要拉氏量中恰好含两个 $\phi$ 的部分，即 $1/f^2$；
- **Born 图**由两个三点顶点 $BB\phi$ 组成，每个顶点只需要 $1/f$ 的部分。

程序中由 `ChiralOrder[L, n]` 取出 $1/f^n$ 的部分。

| 量 | 最低含几个 $\phi$ |
|---|---|
| $u_\mu$ | 1 |
| $\Gamma_\mu$ | 2 |
| $\chi_+$ 中与 $\phi$ 有关的部分 | 2 |

## 3. 协变导数：什么时候 $D_\mu\to\partial_\mu$

$D_\mu=\partial_\mu+[\Gamma_\mu,\ ]$ 的第二项至少带**两个** $\phi$。能否丢掉它，取决于同一项里其他因子已经带了几个 $\phi$。

### NLO 的 $b_5$–$b_8$：可以，$D_\nu\to\partial_\nu$

这四项都已含有 $u^\mu u^\nu$，每个 $u$ 至少提供一个 $\phi$，两个外部介子已经用完：

$$
\underbrace{u^\mu u^\nu}_{\ge2\text{ 个 }\phi}\;\underbrace{\partial_\nu B}_{0\text{ 个 }\phi}\;\sim\;\frac1{f^2}\ \ \text{（保留）},\qquad
\underbrace{u^\mu u^\nu}_{\ge2\text{ 个 }\phi}\;\underbrace{[\Gamma_\nu,B]}_{\ge2\text{ 个 }\phi}\;\sim\;\frac1{f^4}\ \ \text{（四个介子，丢掉）}
$$

所以对 $2\to2$ 树图

$$
\boxed{\,D_\nu B\to\partial_\nu B,\qquad \bar B\overleftarrow D_\nu\to\partial_\nu\bar B\,}
$$

这不是近似：在 $1/f^2$ 阶它是严格的，丢掉的项只出现在含四个或更多介子的顶点中。

### LO 的动能项：不可以

$\langle\bar Bi\gamma^\mu D_\mu B\rangle$ 里没有别的介子场，两个 $\phi$ 只能来自 $\Gamma_\mu$。这一项就是 Weinberg–Tomozawa 相互作用，若把 $D_\mu$ 换成 $\partial_\mu$，它就消失了。

其余各项（$D/F$、$b_0$、$b_D$、$b_F$、$b_1$–$b_4$、$c_1$–$c_3$）不含协变导数，没有这个问题。

`Tests/Lagrangian.wlt` 用完整的 $D_\nu$ 重算了 $b_5$–$b_8$，验证它与 $\partial_\nu$ 的差在 $1/f^3$ 及以下为零。

## 4. 用于 $2\to2$ 散射的拉氏量

**WT**

$$
\mathcal L_{WT}=\frac{i}{4f^2}\langle\bar B\gamma^\mu[[\phi,\partial_\mu\phi],B]\rangle
$$

**Born 顶点**（$BB\phi$）

$$
\mathcal L_{D/F}=-\frac{D/F}{\sqrt2 f}\langle\bar B\gamma^\mu\gamma_5[\partial_\mu\phi,B]_\pm\rangle
$$

**NLO 接触项**：把 $\chi_+\to-\frac1{2f^2}\{\phi,\{\phi,\chi\}\}$，$u_\mu\to-\frac{\sqrt2}{f}\partial_\mu\phi$，$D_\nu\to\partial_\nu$ 代入，得

$$
\begin{aligned}
\mathcal L_{b_0,b_D,b_F}={}&-\frac1{2f^2}\Big(b_0\langle\bar BB\rangle\langle\Phi_\chi\rangle+b_D\langle\bar B\{\Phi_\chi,B\}\rangle+b_F\langle\bar B[\Phi_\chi,B]\rangle\Big),\qquad \Phi_\chi=\{\phi,\{\phi,\chi\}\}\\
\mathcal L_{b_1\text{–}b_4}={}&\frac2{f^2}\Big(b_1\langle\bar B[\partial^\mu\phi,[\partial_\mu\phi,B]]\rangle+b_2\langle\bar B\{\partial^\mu\phi,\{\partial_\mu\phi,B\}\}\rangle\\
&\quad+b_3\langle\bar B\{\partial^\mu\phi,[\partial_\mu\phi,B]\}\rangle+b_4\langle\bar BB\rangle\langle\partial^\mu\phi\,\partial_\mu\phi\rangle\Big)\\
\mathcal L_{b_5}={}&\frac{2i\,b_5}{f^2}\Big(\langle\bar B[\partial^\mu\phi,[\partial^\nu\phi,\gamma_\mu\partial_\nu B]]\rangle-\langle(\partial_\nu\bar B)[\partial^\nu\phi,[\partial^\mu\phi,\gamma_\mu B]]\rangle\Big)\\
\mathcal L_{b_6}={}&\frac{2i\,b_6}{f^2}\Big(\langle\bar B[\partial^\mu\phi,\{\partial^\nu\phi,\gamma_\mu\partial_\nu B\}]\rangle-\langle(\partial_\nu\bar B)\{\partial^\nu\phi,[\partial^\mu\phi,\gamma_\mu B]\}\rangle\Big)\\
\mathcal L_{b_7}={}&\frac{2i\,b_7}{f^2}\Big(\langle\bar B\{\partial^\mu\phi,\{\partial^\nu\phi,\gamma_\mu\partial_\nu B\}\}\rangle-\langle(\partial_\nu\bar B)\{\partial^\nu\phi,\{\partial^\mu\phi,\gamma_\mu B\}\}\rangle\Big)\\
\mathcal L_{b_8}={}&\frac{2i\,b_8}{f^2}\Big(\langle\bar B\gamma_\mu\partial_\nu B\rangle-\langle(\partial_\nu\bar B)\gamma_\mu B\rangle\Big)\langle\partial^\mu\phi\,\partial^\nu\phi\rangle\\
\mathcal L_{c_1\text{–}c_3}={}&\frac{2i}{f^2}\Big(c_1\langle\bar B\{[\partial^\mu\phi,\partial^\nu\phi],\sigma_{\mu\nu}B\}\rangle+c_2\langle\bar B[[\partial^\mu\phi,\partial^\nu\phi],\sigma_{\mu\nu}B]\rangle+c_3\langle\bar B\,\partial^\mu\phi\rangle\langle\partial^\nu\phi\,\sigma_{\mu\nu}B\rangle\Big)
\end{aligned}
$$

$\chi_+$ 中的常数项 $2\chi$ 不含介子，只给出重子的质量劈裂。计算中直接使用物理质量，所以它不出现在上面。

## 5. 导出到 FeynRules

`MB_Lag.nb` 把上面的拉氏量写成函数，存入 `Lagrangian/MB_LO_FR.wl` 和 `Lagrangian/MB_NLO_FR.wl`：

| 拉氏量 | 函数 | 省略的因子 |
|---|---|---|
| WT | `LMBWTFeynRule[Bbar, B, φ]` | $1/f^2$ |
| $D$、$F$ | `LMBDFeynRule`、`LMBFFeynRule` | 每个顶点 $1/f$ |
| $b_0,b_D,b_F$ | `LMBb0DFFeynRule[Bbar, B, φ, χ]` | $1/f^2$ |
| $b_1$–$b_8$、$c_1$–$c_3$ | `LMBb1FeynRule`、…、`LMBc3FeynRule` | $1/f^2$ |

**函数中不含 $f$**，其他数值系数都保留（例如 WT 的 $1/4$）。每个 $MB\to MB$ 树图振幅最后统一乘 $1/f^2$，或对不同介子取 $1/(f_1f_2)$。

## 6. 关于 $D/F$ 项的符号

本包按文献 [1] 取 $+\frac{D/F}2$。如果从 Krause [2] 的原始形式 $\bar Bi\gamma_5\gamma^\mu[\Delta_\mu,B]_\pm$ 出发，交换 $\gamma_5$ 和 $\gamma^\mu$ 会得到 $-\frac{D/F}2$（见 `note3`）。两者相差 $(D,F)\to(-D,-F)$。Born 图是 $D$、$F$ 的二次式，所以 $MB\to MB$ 的结果与这个符号无关。

## 7. 步骤总览

| 步骤 | 打开的文件 | 用到的软件 | 产生的文件 |
|---|---|---|---|
| 1. 推导拉氏量 | `Lagrangian/MB_Lag.nb` | 只用 Mathematica | `Lagrangian/MB_LO_FR.wl`、`MB_NLO_FR.wl` |
| 2. 费曼规则 | `Models/Models.nb` | FeynRules | `Models/WT`、`Born`、`b0DF`、`b14`、`b58`、`c13` |
| 3. 顶点因子 | `Notebooks/VertexFactor/*.nb` | FeynArts + FeynCalc | – |
| 4. 分波和势 | `Notebooks/PartialWave/*.nb` | FeynArts + FeynCalc | – |

第 1、2 步的结果已经保存在包里。**拉氏量不变时，直接从第 3 步开始。** 改了拉氏量，才需要从第 1 步依次重做。

目前分波的 notebook 有 WT 和 Born，NLO 的还没有做。

### 一步一个内核

FeynRules、FeynCalc 和推导拉氏量的程序有同名的函数，不能放在同一个内核里。所以：

1. 按顺序做，一次只运行一个 notebook；
2. 做完一步就退出内核（菜单 Evaluation → Quit Kernel，或运行 `Quit[]`），再打开下一个。

第 3、4 步用的是同一套软件，可以在同一个内核里做。如果装错了组合，包会提示并停止。

### 需要的软件

- FeynCalc（包括 FeynArts）：第 3、4 步。加载 `MBChPT` 时会自动加载，不必自己写 `$LoadAddOns`。
- FeynRules：只有第 2 步需要。官方版本有一个错误，会把 `c13` 模型中的同一个结构列两遍，使振幅变成 2 倍（[FeynRules issue #9](https://github.com/FeynRules/FeynRules/issues/9)）。重新生成模型前，要先在安装的 FeynRules 中改正它。若模型里有重复的结构，本包会报 `MBDiagrams::dup` 并停止。

## 8. 加载

在 `Notebooks/` 的子文件夹里的 notebook 中：

```mathematica
PacletDirectoryLoad[NotebookDirectory[] <> "../.."];
Needs["MBChPT`"]
```

在别处使用时，把第一行换成包的完整路径。推导拉氏量的部分是单独的，用 ``Needs["MBChPT`Lagrangian`"]`` 加载。

粒子用 FeynArts 的场表示：

| `S[1]` | `S[2]` | `S[3]` | `S[4]` | `S[5]` | `-S[1]` | `-S[3]` | `-S[4]` |
|---|---|---|---|---|---|---|---|
| $\pi^+$ | $\pi^0$ | $K^+$ | $K^0$ | $\eta$ | $\pi^-$ | $K^-$ | $\bar K^0$ |

| `F[1]` | `F[2]` | `F[3]` | `F[4]` | `F[5]` | `F[6]` | `F[7]` | `F[8]` |
|---|---|---|---|---|---|---|---|
| $p$ | $n$ | $\Lambda$ | $\Sigma^+$ | $\Sigma^0$ | $\Sigma^-$ | $\Xi^0$ | $\Xi^-$ |

过程写成 `{介子 k1, 重子 p1} -> {介子 k2, 重子 p2}`。

## 9. 顶点因子

振幅 = $\frac1{f_1f_2}\times$ 顶点因子 $C$ $\times$ 结构 $S$。$C$ 含味道系数和低能常数，$S$ 含能量和自旋。程序对每个过程都检查这个等式。

```mathematica
(* 一个过程：K- p -> pi0 Lambda *)
MBAmplitude["WT", {-S[3], F[1]} -> {S[2], F[3]}]
MBVertexFactor["WT", {-S[3], F[1]} -> {S[2], F[3]}]
MBStructure["WT"]
```

```mathematica
(* 所有 S = -1, Q = 0 的道 *)
MBChannel[-1, 0]
MBChannelMass[-1, 0]
MBVertexFactor["WT", MBChannel[-1, 0]] // MatrixForm
```

```mathematica
(* 同位旋基：S = -1, Q = 0, I = 0 *)
MBIsospinChannel[-1, 0, 0]
MBToIsospin[MBVertexFactor["WT", MBChannel[-1, 0, 0]], -1, 0, 0] // MatrixForm
```

模型名是 `"WT"`、`"Born"`、`"b0DF"`、`"b14"`、`"b58"`、`"c13"`。其中两个的输出不同：

- `"Born"` 给出 `<|"s" -> <|重子 -> 矩阵|>, "u" -> <|重子 -> 矩阵|>|>`，按道和交换的重子分开；
- `"b58"` 给出四个矩阵，对应四个结构。

## 10. 分波和势

$$
V_{ij}(W)=-\frac{1}{f_if_j}\,C_{ij}\,F(W;m_i,M_i;m_j,M_j)
$$

`MBPartialWave[模型, l, ±1]` 给出 $F$，第三个参数 `1` 表示 $J=l+\frac12$，`-1` 表示 $J=l-\frac12$。

```mathematica
FWT = MBPartialWave["WT", 0, 1]       (* S 波 *)
MBPartialWave["WT", 1, -1]            (* P 波, J = 1/2 *)
FBorn = MBPartialWave["Born", 0, 1]   (* M 是交换重子的质量 *)
```

```mathematica
ch = MBChannel[-1, 0]; masses = MBChannelMass[-1, 0];
VWT = MBPotential[FWT, MBVertexFactor["WT", ch], masses];
VBorn = MBPotential[FBorn, MBVertexFactor["Born", ch], masses];
VWT /. MBMassPDG /. W -> 1450.
VBorn /. MBMassPDG /. {Dp -> 0.8, Fp -> 0.46, W -> 1450.}
```

`MBPotential` 对 Born 会自动把 s、u 道和所有交换的重子加起来。**结果不含 $1/(f_if_j)$**，需要自己乘。

同位旋基用同样的方法。`MBMassPDG` 只有各电荷态的质量，所以多重态的平均质量要从粒子表算出（第 3 列是质量，第 7 列是多重态的质量符号）：

```mathematica
VI0 = MBPotential[FWT, MBToIsospin[MBVertexFactor["WT", MBChannel[-1, 0, 0]], -1, 0, 0], MBIsospinChannel[-1, 0, 0]];
average = #[[1, 7]] -> Mean[#[[All, 3]]] & /@ GatherBy[Join[MBMesons, MBBaryons], #[[7]] &]
VI0 /. average /. W -> 1450.
```

### 分步推导

`MBPartialWave` 一步给出结果。要看中间过程，用 `//` 把每一步连起来：

```mathematica
MBStructure["WT"] // MBSandwich // MBSpinParts // MBOnShell // MBTotalEnergy // MBProject[0, 1]
```

| 函数 | 作用 |
|---|---|
| `MBDiracEquation` | 可选：先用狄拉克方程化简，$u$ 道的中间式子会短很多 |
| `MBSandwich` | 矩阵乘法 $\bar u(p_2)\,S\,u(p_1)$ |
| `MBSpinParts` | 读出 $f_1$、$f_2$：$f_1+f_2\,(\sigma\cdot\hat p_2)(\sigma\cdot\hat p_1)$ |
| `MBOnShell` | $q^2=E^2-M^2=(E+M)(E-M)$ |
| `MBTotalEnergy` | $\omega=W-E$ |
| `MBProject[l, ±1]` | $\frac12\int_{-1}^1dx\,[f_1P_l(x)+f_2P_{l\pm1}(x)]$ |

Born 的 $u$ 道含 `MBL[l, M]` $=\frac12\int_{-1}^1dx\,\frac{P_l(x)}{u-M^2}$，用 `/. MBLExplicit` 写成对数。

## 11. 测试和注意事项

每次改动包以后，在新内核中运行测试，一个文件一个内核：

```mathematica
TestReport["<路径>/MBChPT/Tests/PartialWave.wlt"]
```

测试文件有 `Lagrangian.wlt`、`Channels.wlt`、`VertexFactor_1.wlt`、`VertexFactor_2.wlt`、`PartialWave.wlt`。

- 不要给 `s1`、`s2` 赋值：它们是 FeynArts 模型文件里的自旋指标，赋值后 Born 会出错。
- 不要给 `W`、`x`、`M`、`m1`、`E1` 等包里的符号赋值，代入数值时用替换规则 `/.`。
- 更新包以后，先退出内核再重新加载。

## 参考文献

1. J.-X. Lu, L.-S. Geng, X.-L. Ren, M.-L. Du, Phys. Rev. D **99**, 054024 (2019), arXiv:1812.03799
2. A. Krause, Helv. Phys. Acta **63**, 3 (1990)
