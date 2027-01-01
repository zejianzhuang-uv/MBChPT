# MBChPT

**Documentation: how to use the package** ([web page](https://zejianzhuang-uv.github.io/MBChPT/docs/))

A Mathematica package for meson-baryon scattering, $MB\to MB$, in SU(3) chiral perturbation theory. It goes from the chiral Lagrangian to the Feynman rules, the vertex factors, and the partial-wave amplitudes.

- Sections 1–6: **from the original Lagrangian to the Lagrangian needed for $2\to2$ scattering** (derivation in `Notebooks/1_Lagrangian/MB_Lag.nb`)
- Sections 7–11: **how to use the package**
- Design of the export from the Lagrangian to FeynRules (flavor sums and the spinor chain $\bar B\cdot\Gamma\cdot B$): [web page](https://zejianzhuang-uv.github.io/MBChPT/docs/design.html), PDF in [English](docs/FeynRules_export_design_en.pdf) and [Chinese](docs/FeynRules_export_design_zh.pdf)

## 1. Original Lagrangian

We use the form given by Lu et al. [1]. Here $\langle\cdots\rangle$ is the flavor trace. In $[A,B]_\pm$, $D$ goes with the anticommutator $\{\,,\}$ and $F$ with the commutator $[\,,]$.

**Leading order (LO)**

$$
\mathcal L^{(1)}=\langle\bar B(i\gamma^\mu D_\mu-m_0)B\rangle+\frac{D/F}{2}\langle\bar B\gamma^\mu\gamma_5[u_\mu,B]_\pm\rangle
$$

**Next-to-leading order (NLO)**, the 14 terms relevant to scattering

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

with $\sigma_{\mu\nu}=\frac i2[\gamma_\mu,\gamma_\nu]$. $D_\nu B$ is the covariant derivative acting on $B$, and $\bar B\overleftarrow D_\nu$ is the covariant derivative acting on $\bar B$:

$$
D_\nu B=\partial_\nu B+[\Gamma_\nu,B],\qquad \bar B\overleftarrow D_\nu=\partial_\nu\bar B+[\Gamma_\nu,\bar B]
$$

**Building blocks**

$$
u=\exp\left(\frac{i\phi}{\sqrt2 f}\right),\quad
u_\mu=i\left(u^\dagger\partial_\mu u-u\,\partial_\mu u^\dagger\right),\quad
\Gamma_\mu=\frac12\left(u^\dagger\partial_\mu u+u\,\partial_\mu u^\dagger\right),\quad
\chi_+=u^\dagger\chi u^\dagger+u\chi u
$$

with $\chi=\mathrm{diag}(m_\pi^2,\,m_\pi^2,\,2m_K^2-m_\pi^2)$. The meson matrix is

$$
\phi=\begin{pmatrix}\frac{\pi^0}{\sqrt2}+\frac{\eta}{\sqrt6}&\pi^+&K^+\\ \pi^-&-\frac{\pi^0}{\sqrt2}+\frac{\eta}{\sqrt6}&K^0\\ K^-&\bar K^0&-\frac{2}{\sqrt6}\eta\end{pmatrix}
$$

It does not contain the overall factor $\sqrt2$ of Ref. [1]: $\phi_{\text{Ref. [1]}}=\sqrt2\,\phi_{\text{here}}$. The baryon matrix is the same as in Ref. [1]; see `Models/particle.fr`.

## 2. Expansion in meson fields

$$
u_\mu=-\frac{\sqrt2}{f}\partial_\mu\phi+O(\phi^3),\qquad
\Gamma_\mu=\frac{1}{4f^2}[\phi,\partial_\mu\phi]+O(\phi^4),\qquad
\chi_+=2\chi-\frac{1}{2f^2}\{\phi,\{\phi,\chi\}\}+O(\phi^4)
$$

Each meson field comes with a factor $1/f$. An $MB\to MB$ tree diagram has two external mesons, so:

- the **contact terms** (WT and all NLO terms) need only the part of the Lagrangian with exactly two $\phi$, of order $1/f^2$;
- the **Born diagrams** consist of two three-point vertices $BB\phi$, and each vertex needs only the part of order $1/f$.

In the code, `ChiralOrder[L, n]` extracts the part of order $1/f^n$.

| Quantity | Minimum number of $\phi$ |
|---|---|
| $u_\mu$ | 1 |
| $\Gamma_\mu$ | 2 |
| $\phi$-dependent part of $\chi_+$ | 2 |

## 3. Covariant derivative: when does $D_\mu$ reduce to $\partial_\mu$?

The second part of $D_\mu=\partial_\mu+[\Gamma_\mu,\ ]$ contains at least **two** $\phi$. Whether it can be dropped depends on how many $\phi$ the other factors of the same term already contain.

### NLO terms $b_5$–$b_8$: yes, $D_\nu\to\partial_\nu$

These four terms already contain $u^\mu u^\nu$. Each $u$ provides at least one $\phi$, so the two external mesons are already used up:

$$
\underbrace{u^\mu u^\nu}_{\ge2\ \phi}\;\underbrace{\partial_\nu B}_{0\ \phi}\;\sim\;\frac1{f^2}\ \ \text{(kept)},\qquad
\underbrace{u^\mu u^\nu}_{\ge2\ \phi}\;\underbrace{[\Gamma_\nu,B]}_{\ge2\ \phi}\;\sim\;\frac1{f^4}\ \ \text{(four mesons, dropped)}
$$

For $2\to2$ tree diagrams we can therefore replace

$$
\boxed{\,D_\nu B\to\partial_\nu B,\qquad \bar B\overleftarrow D_\nu\to\partial_\nu\bar B\,}
$$

This is not an approximation. It is exact at order $1/f^2$: the dropped terms appear only in vertices with four or more mesons.

### LO kinetic term: no

$\langle\bar Bi\gamma^\mu D_\mu B\rangle$ contains no other meson field, so the two $\phi$ can come only from $\Gamma_\mu$. This part is the Weinberg–Tomozawa interaction, and it would be lost if $D_\mu$ were replaced by $\partial_\mu$.

The other interaction terms ($D/F$, $b_0$, $b_D$, $b_F$, $b_1$–$b_4$, $c_1$–$c_3$) contain no covariant derivative, so the question does not arise.

`Tests/Lagrangian.wlt` recalculates $b_5$–$b_8$ with the full $D_\nu$ and verifies that the difference from $\partial_\nu$ vanishes up to order $1/f^3$.

## 4. Lagrangian for $2\to2$ scattering

**WT**

$$
\mathcal L_{WT}=\frac{i}{4f^2}\langle\bar B\gamma^\mu[[\phi,\partial_\mu\phi],B]\rangle
$$

**Born vertices** ($BB\phi$)

$$
\mathcal L_{D/F}=-\frac{D/F}{\sqrt2 f}\langle\bar B\gamma^\mu\gamma_5[\partial_\mu\phi,B]_\pm\rangle
$$

**NLO contact terms.** Substituting $\chi_+\to-\frac1{2f^2}\{\phi,\{\phi,\chi\}\}$, $u_\mu\to-\frac{\sqrt2}{f}\partial_\mu\phi$, and $D_\nu\to\partial_\nu$ gives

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

The constant part $2\chi$ of $\chi_+$ contains no mesons and only splits the baryon masses. We use the physical masses, so it does not appear above.

## 5. Export to FeynRules

`MB_Lag.nb` writes these Lagrangians as functions to `Output/Lagrangian/MB_LO_FR.wl` and `Output/Lagrangian/MB_NLO_FR.wl`:

| Lagrangian | Function | Factor left out |
|---|---|---|
| WT | `LMBWTFeynRule[Bbar, B, φ]` | $1/f^2$ |
| $D$, $F$ | `LMBDFeynRule`, `LMBFFeynRule` | $1/f$ per vertex |
| $b_0,b_D,b_F$ | `LMBb0DFFeynRule[Bbar, B, φ, χ]` | $1/f^2$ |
| $b_1$–$b_8$, $c_1$–$c_3$ | `LMBb1FeynRule`, ..., `LMBc3FeynRule` | $1/f^2$ |

**The functions do not contain $f$.** All other numerical factors are kept (for example, the $1/4$ of WT). At the end, multiply every $MB\to MB$ tree result by $-1/f^2$, or by $-1/(f_1f_2)$ if the mesons have different decay constants. The minus sign is our convention for the amplitude; see section 9.

## 6. Sign of the $D/F$ term

This package uses $+\frac{D/F}2$, as in Ref. [1]. Starting from the original form of Krause [2], $\bar Bi\gamma_5\gamma^\mu[\Delta_\mu,B]_\pm$, and interchanging $\gamma_5$ and $\gamma^\mu$ gives $-\frac{D/F}2$ instead. The two differ by $(D,F)\to(-D,-F)$. The Born diagrams are quadratic in $D$ and $F$, so the $MB\to MB$ results do not depend on this sign.

## 7. Overview of the steps

The folder is organized as follows:

```
MBChPT/
├── Lagrangian.wl, FeynRule.wl, Amplitude.wl    the files that you load
├── Kernel/       internal code
├── Models/       particle.fr and the six FeynArts models
├── Output/       files written by the package; do not edit them by hand
├── Notebooks/    worked examples, numbered by step
├── Tests/        tests
└── docs/         web pages and PDFs
```

There are four steps:

| Step | Load | Notebooks (in `Notebooks/`) | Software | Output |
|---|---|---|---|---|
| 1. Derive the Lagrangian | `Lagrangian` | `1_Lagrangian/MB_Lag.nb` | Mathematica only | `Output/Lagrangian/` |
| 2. Feynman rules | `FeynRule` | `2_FeynRule/Models.nb` | FeynRules | `Models/` |
| 3. Vertex factors | `Amplitude` | `3_Amplitude/*.nb` | FeynArts + FeynCalc | `Output/VertexFactor/` |
| 4. Partial waves and potential | `Amplitude` with the add-on `PartialWave` | `4_PartialWave/*.nb` | FeynArts + FeynCalc | – |

The results of steps 1 and 2 are included in the package. **If the Lagrangian does not change, start with step 3.** Repeat the steps from the beginning only after changing the Lagrangian.

There is one partial-wave notebook for each of the six groups: WT, Born, `b0DF`, `b14`, `b58`, and `c13`.

### One part, one kernel

FeynRules, FeynCalc, and the code that derives the Lagrangian define functions with the same names, so they cannot be loaded into the same kernel. Load one part, run its notebook, and quit the kernel (menu Evaluation → Quit Kernel, or `Quit[]`) before loading another part. If a conflicting package is loaded, the part prints a message and stops. The parts exchange their results only through files.

Run one Born notebook at a time: FeynCalc may rewrite the model files the first time they are used.

### Required software

- FeynCalc with FeynArts, for steps 3 and 4. `Amplitude` loads both automatically.
- FeynRules, for step 2 only. `FeynRule` loads it automatically from `$UserBaseDirectory/Applications/FeynRules`. The official version has a bug: it lists the same structure twice in the `c13` model, which makes the amplitude too large by a factor of 2 ([FeynRules issue #9](https://github.com/FeynRules/FeynRules/issues/9)). Fix the installed FeynRules before generating the models again. If a model contains a repeated structure, this package reports `MBDiagrams::dup` and stops.

## 8. Installing and loading

To install the package, copy the folder `MBChPT` to `$UserBaseDirectory/Applications/`, next to FeynRules and FeynCalc. Keep the subfolders together, because the parts read each other's files. `Notebooks/` and `Tests/` are not needed for your own calculations.

Then load one part in any notebook. Vertex factors (step 3):

```mathematica
SetDirectory[$UserBaseDirectory <> "/Applications/MBChPT"];
<<Amplitude`
```

Partial waves (step 4) are an add-on of `Amplitude`, loaded in the same way as FeynArts in FeynCalc:

```mathematica
SetDirectory[$UserBaseDirectory <> "/Applications/MBChPT"];
$LoadAddOns = {"PartialWave"};
<<Amplitude`
```

FeynCalc and FeynArts are loaded automatically; do not add them to `$LoadAddOns`.

Lagrangian (step 1) and Feynman rules (step 2), each in its own kernel:

```mathematica
SetDirectory[$UserBaseDirectory <> "/Applications/MBChPT"];
<<Lagrangian`
```

```mathematica
SetDirectory[$UserBaseDirectory <> "/Applications/MBChPT"];
<<FeynRule`
```

After loading, the working directory is the folder of the package. To save your own files next to your notebook, run `SetDirectory[NotebookDirectory[]]` after loading.

Without installing, use the full path of the package instead of `$UserBaseDirectory <> "/Applications/MBChPT"`. The notebooks in `Notebooks/` find the package by themselves.

Particles are denoted by FeynArts fields:

| `S[1]` | `S[2]` | `S[3]` | `S[4]` | `S[5]` | `-S[1]` | `-S[3]` | `-S[4]` |
|---|---|---|---|---|---|---|---|
| $\pi^+$ | $\pi^0$ | $K^+$ | $K^0$ | $\eta$ | $\pi^-$ | $K^-$ | $\bar K^0$ |

| `F[1]` | `F[2]` | `F[3]` | `F[4]` | `F[5]` | `F[6]` | `F[7]` | `F[8]` |
|---|---|---|---|---|---|---|---|
| $p$ | $n$ | $\Lambda$ | $\Sigma^+$ | $\Sigma^0$ | $\Sigma^-$ | $\Xi^0$ | $\Xi^-$ |

A process is written as `{meson k1, baryon p1} -> {meson k2, baryon p2}`.

## 9. Vertex factors

Our convention for the amplitude is

$$
\text{Amp}_{ij}=-\frac{1}{f_if_j}\,C_{ij}\,S
$$

The vertex factor $C_{ij}$ contains the flavor coefficients and the low-energy constants, and the structure $S$ contains the energy and spin dependence. The minus sign comes from $V=-\mathcal M$, where $\mathcal M$ is the Feynman amplitude ($i\mathcal M$ = sum of the diagrams).

`MBAmplitude` returns $C_{ij}\,S$, that is, $\mathcal M$ without $1/(f_if_j)$. **It does not contain the minus sign**, which is added in `MBPotential`. The code checks for every process that the FeynArts amplitude equals $C_{ij}\,S$.

```mathematica
(* one process: K- p -> pi0 Lambda *)
MBAmplitude["WT", {-S[3], F[1]} -> {S[2], F[3]}]
MBVertexFactor["WT", {-S[3], F[1]} -> {S[2], F[3]}]
MBStructure["WT"]
```

```mathematica
(* all channels with S = -1, Q = 0 *)
MBChannel[-1, 0]
MBChannelMass[-1, 0]
MBVertexFactor["WT", MBChannel[-1, 0]] // MatrixForm
```

```mathematica
(* isospin basis: S = -1, Q = 0, I = 0 *)
MBIsospinChannel[-1, 0, 0]
MBToIsospin[MBVertexFactor["WT", MBChannel[-1, 0, 0]], -1, 0, 0] // MatrixForm
```

The isospin states themselves, and the matrix of their coefficients:

```mathematica
MBIsospinState[-1, 0, 0] /. MBName
MBIsospinMatrix[-1, 0, 0] // MatrixForm
```

The phases are $|\pi^+\rangle=-|1,1\rangle$, $|K^-\rangle=-|\tfrac12,-\tfrac12\rangle$, $|\Sigma^+\rangle=-|1,1\rangle$, $|\Xi^-\rangle=-|\tfrac12,-\tfrac12\rangle$, and $+1$ for all other particles. `MBIsospinState`, `MBIsospinMatrix`, and `MBToIsospin` also accept a list of channels instead of $S$ and $Q$, for example `MBIsospinState[{{S[1], -S[1]}, {S[2], S[2]}, {-S[1], S[1]}}, 0]` for $\pi\pi$ with $I=0$.

The vertex factors can be written as bodies of Julia functions, without the function headers, so that they are easy to use in other code. This creates one text file for each model (`WT.txt`, `Born.txt`, `b0DF.txt`, `b14.txt`, `b58.txt`, `c13.txt`) in the folder `Output/VertexFactor/` of the package; do not edit these files by hand:

```mathematica
MBExportVertexFactor[]
```

To write one of them as a Julia file, with the function headers, into a folder of your choice (no new calculation):

```mathematica
WTToJulia["<folder>"]     (* WT.jl *)
```

`BornToJulia`, `b0DFToJulia`, `b14ToJulia`, `b58ToJulia`, and `c13ToJulia` work in the same way. The types in the function headers, `AbstractMesonBaryonMass` and `MesonBaryonLECs`, are not defined in these files.

The models are `"WT"`, `"Born"`, `"b0DF"`, `"b14"`, `"b58"`, and `"c13"`. Two of them return a different form:

- `"Born"` returns `<|"s" -> <|baryon -> matrix|>, "u" -> <|baryon -> matrix|>|>`, separated by channel and exchanged baryon;
- `"b58"` returns four matrices, one for each of its four structures.

## 10. Partial waves and potential

This section needs the add-on `PartialWave` (section 8).

$$
V_{ij}(W)=-\frac{1}{f_if_j}\,C_{ij}\,F(W;m_i,M_i;m_j,M_j)
$$

`MBPartialWave[model, l, ±1]` gives $F$. The third argument is `1` for $J=l+\frac12$ and `-1` for $J=l-\frac12$.

```mathematica
FWT = MBPartialWave["WT", 0, 1]       (* S wave *)
MBPartialWave["WT", 1, -1]            (* P wave, J = 1/2 *)
FBorn = MBPartialWave["Born", 0, 1]   (* M is the mass of the exchanged baryon *)
```

```mathematica
ch = MBChannel[-1, 0]; masses = MBChannelMass[-1, 0];
VWT = MBPotential[FWT, MBVertexFactor["WT", ch], masses];
VBorn = MBPotential[FBorn, MBVertexFactor["Born", ch], masses];
VWT /. MBMassPDG /. W -> 1450.
VBorn /. MBMassPDG /. {Dp -> 0.8, Fp -> 0.46, W -> 1450.}
```

For Born, `MBPotential` adds the s and u channels and all exchanged baryons. For `b58`, `MBPartialWave` returns a list for the four structures, and `MBPotential` adds them. **The result does not include $1/(f_if_j)$**; multiply by it yourself.

The isospin basis works in the same way. `MBMassPDG` contains only the masses of the charge states, so the average mass of each multiplet is calculated from the particle tables (column 3 is the mass, column 7 the mass symbol of the multiplet):

```mathematica
VI0 = MBPotential[FWT, MBToIsospin[MBVertexFactor["WT", MBChannel[-1, 0, 0]], -1, 0, 0], MBIsospinChannel[-1, 0, 0]];
average = #[[1, 7]] -> Mean[#[[All, 3]]] & /@ GatherBy[Join[MBMesons, MBBaryons], #[[7]] &]
VI0 /. average /. W -> 1450.
```

### Step by step

`MBPartialWave` gives the result in one go. To see the intermediate expressions, chain the steps with `//`:

```mathematica
MBStructure["WT"] // MBSandwich // MBSpinParts // MBOnShell // MBTotalEnergy // MBProject[0, 1]
```

| Function | What it does |
|---|---|
| `MBDiracEquation` | optional: simplifies with the Dirac equation first, which makes the intermediate $u$-channel expressions much shorter |
| `MBSandwich` | matrix product $\bar u(p_2)\,S\,u(p_1)$ |
| `MBSpinParts` | reads off $f_1$ and $f_2$ in $f_1+f_2\,(\sigma\cdot\hat p_2)(\sigma\cdot\hat p_1)$ |
| `MBOnShell` | $q^2=E^2-M^2=(E+M)(E-M)$ |
| `MBTotalEnergy` | $\omega=W-E$ |
| `MBProject[l, ±1]` | $\frac12\int_{-1}^1dx\,[f_1P_l(x)+f_2P_{l\pm1}(x)]$ |

The Born $u$ channel contains `MBL[l, M]` $=\frac12\int_{-1}^1dx\,\frac{P_l(x)}{u-M^2}$. Use `/. MBLExplicit` to write it as a logarithm.

## 11. Tests and notes

After changing the package, run the tests in fresh kernels, one file per kernel:

```mathematica
TestReport["<path>/MBChPT/Tests/PartialWave.wlt"]
```

The test files are `Lagrangian.wlt`, `Channels.wlt`, `VertexFactor_1.wlt`, `VertexFactor_2.wlt`, and `PartialWave.wlt`. `Lagrangian.wlt` needs its own kernel because it loads a different part. `Channels.wlt` and the two `VertexFactor` files compare with older results in `../FeynRule`, which is not part of this package; without that folder they cannot run.

- Do not assign values to `S` or `F`. They are the FeynArts meson and baryon fields.
- Do not assign values to `s1` or `s2`. They are spin indices in the FeynArts model files, and Born fails if they have values.
- Do not assign values to package symbols such as `W`, `x`, `M`, `m1`, or `E1`. Use replacement rules (`/.`) to insert numbers.
- After updating the package, quit the kernel and load the package again.

## References

1. J.-X. Lu, L.-S. Geng, X.-L. Ren, M.-L. Du, Phys. Rev. D **99**, 054024 (2019), arXiv:1812.03799
2. A. Krause, Helv. Phys. Acta **63**, 3 (1990)
