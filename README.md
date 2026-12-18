# Constructive proofs of a single overhanging wave, a global branch and a surface of global branches of overhanging periodic steady water waves

Table of contents

* [Introduction](#introduction)
* [Steady water waves with constant vorticity](#steady-water-waves-with-constant-vorticity)
* [Constructive proof of a single overhanging wave](#constructive-proof-of-a-single-overhanging-wave-folder-single-wave-proof)
* [Proof of the local bifurcating branch](#proof-of-the-local-bifurcating-branch-folder-local_branch)
* [Proof of the global branch at fixed vorticity and its geometric transitions](#proof-of-the-global-branch-at-fixed-vorticity-and-its-geometric-transitions-folder-main_branch)
* [Proof of the surface of global branches](#proof-of-the-surface-of-global-branches-folder-surface_branch)
* [Extension of the surface and proof of the main theorem](#extension-of-the-surface-and-proof-of-the-main-theorem-folder-surface_extension)
* [Installation and reproducibility](#installation-and-reproducibility)
* [Utilisation and References](#utilisation-and-references)
* [License and Citation](#license-and-citation)
* [Contact](#contact)


# Introduction

This Julia code is a complement to the article

#### [[1]](water-waves.pdf) [Global Bifurcation and the Constructive Existence of Overhanging Periodic Steady Water Waves](water-waves.pdf), Matthieu Cadiot and Susanna V. Haziot

as it provides the rigorous computations supporting the computer-assisted proofs of the paper. The theorem, equation and table numbers below refer to the version of [[1]](water-waves.pdf) included in this repository.

The main result of [[1]](water-waves.pdf) (Theorem 1.1) concerns steady periodic water waves with constant vorticity $\gamma$, at gravity $g=1$, conformal mean depth $h=2$ and wavelength $2\pi$. For **every** $\gamma\leq-\sqrt{6}$, the branch of waves bifurcating from the flat state is followed, as the relative mass flux decreases, through embedded overhanging waves up to a first self-contact, at which two regular arcs of the surface meet tangentially above the trough while the relative speed on the surface remains positive. In dimensionless form, the result holds at conformal depth $kH=2$ for every adverse vorticity $\gamma<0$ with $0 < gk/\gamma^2 \leq 1/6$, where $k$ is the wavenumber. The proof constructs a two-parameter surface of exact solutions, covered by 44 parameter cells and 4,503 rectangles on which the Newton–Kantorovich bounds are verified.

Each proof relies on the Newton–Kantorovich theorem. Around a numerical approximation $\overline U$, one computes rigorous bounds $Y,Z_1,Z_2$ and verifies the *radii polynomial* inequalities

$$
Y-(1-Z_1)r+\tfrac{1}{2}Z_2r^2<0 \qquad\text{and}\qquad Z_1+Z_2r<1
$$

at two radii $r^-<r^+$. There exists an exact solution within distance $r^-$ of $\overline U$, and it is the only solution within distance $r^+$.

The repository is organised in five folders, following the constructive results of Section 9 of [[1]](water-waves.pdf).

- [`single wave proof`](single%20wave%20proof) contains the proof of a single overhanging wave at $\gamma=-5$ (Theorem 9.1).
- [`local_branch`](local_branch) contains the proof of the local branch bifurcating from the flat state (Theorem 9.2).
- [`main_branch`](main_branch) contains the proof of the global branch at $\gamma=-5$ and of its two geometric transitions (Theorems 9.3 and 9.4).
- [`surface_branch`](surface_branch) contains the proof of the surface of global branches for $\gamma\leq-5$ (Theorem 9.5).
- [`surface_extension`](surface_extension) extends the proof to $-5\leq\gamma\leq-\sqrt{6}$ and identifies the five parts of the surface (Theorem 9.5).


# Steady water waves with constant vorticity

We consider steady, two-dimensional, periodic gravity water waves with constant vorticity $\gamma$, propagating at wave speed $c$ over a flat bed. Using a conformal map from a fixed strip to the (a priori unknown, possibly overhanging) fluid domain, the free-boundary Euler equations are reduced to a single scalar equation posed on the free surface. Writing the surface elevation as a cosine Fourier series $a$, and denoting by $Q$ the Bernoulli constant and by $m$ the relative mass flux, the profiles are the zeros of the nonlinear map $F(U)=0$ with augmented unknown $U=(Q,a)$.

$$
F(U) =
\begin{pmatrix}
a_0 - h \\
\left(m\,\mathbb{D}_y e_0 + \tfrac{1}{2}\gamma\,\mathbb{D}_y(a^2) - \gamma\,a\,\mathbb{D}_y a\right)^2 - (Q - 2g\,a)\left((\mathbb{D}_x a)^2 + (\mathbb{D}_y a)^2\right)
\end{pmatrix}
= 0.
$$

Here $g$ is the gravitational constant, $h$ the (conformal) mean depth, $e_0$ the constant identity sequence, and $\mathbb{D}_x, \mathbb{D}_y$ are the Fourier multiplier operators induced by the conformal map. $\mathbb{D}_x$ is spatial differentiation (symbol $in$ on mode $n$) and $\mathbb{D}_y$ has symbol $n\coth(nh)$ (and $1/h$ at $n=0$). The first component fixes the conformal depth, while the second is the Bernoulli dynamic boundary condition.

The physical profile is reconstructed through $\xi_x=\mathbb{D}_y a$ and $\xi(0)=0$. A profile is a **graph** when $\xi_x>0$ everywhere and is **overhanging** when $\xi_x<0$ somewhere. On the half-period $(-\pi,0)$, the inequality $\xi<-\pi$ at an interior point detects a crossing of the trough line.

For the computations we take $g=1$, $h=2$ and wavelength $2\pi$. In the folders `single wave proof`, `local_branch` and `main_branch`, the vorticity is fixed to $\gamma=-5$.

In the folders `surface_branch` and `surface_extension`, the vorticity is a second parameter. Denoting by $f(U;m,\gamma,g)$ the second component of $F$, we have

$$
f\big((Q,a);m,\gamma,g\big) = \gamma^2 f\Big(\big(Q/\gamma^2,a\big);\tfrac{m}{\lvert\gamma\rvert},-1,\tfrac{g}{\gamma^2}\Big),
$$

so that a wave with parameters $(m,\gamma,g)$ is a wave with vorticity $-1$, gravity $\nu = g/\gamma^2$, mass flux $m/\lvert\gamma\rvert$ and Bernoulli constant $Q/\gamma^2$, with the same profile $a$. The computations are carried out in these rescaled variables (with $\nu=1/25$ for the proofs at $\gamma=-5$), in which the range $\gamma\leq-\sqrt{6}$ becomes the compact interval $0\leq\nu\leq 1/6$. The two parameters of the surface are $\lambda$, the velocity of the bifurcating flat state, which is related to $\nu$ by the dispersion relation $\lambda^2=\tanh(2)(\lambda+\nu)$, and $\sigma = \overline{m}(\lambda)-m$, the decrease of the rescaled mass flux from its bifurcation value $\overline{m}(\lambda)=2\lambda-2$. The parameter $\sigma$ is denoted by $s$ in Theorem 1.1 of [[1]](water-waves.pdf).


# Constructive proof of a single overhanging wave (folder `single wave proof`)

The code `main_proof.jl` provides the computer-assisted proof of existence of a single, strongly overhanging wave at $\gamma=-5$ and at the fixed mass flux $m=-0.85$ (Theorem 9.1 of [[1]](water-waves.pdf)). The numerical approximation is stored in `U.jld2`, both in physical variables (`U_big`) and in the rescaled variables in which the bounds are computed (`U_cheb`, of Fourier order 200). The script proceeds in three steps.

First, the script assembles the Jacobian $DF(\overline U)$ together with an approximate inverse $A$. The construction of $A$ combines a finite-dimensional numerical inverse with an *analytic tail correction*. The injectivity of $A$ follows from the computation of the winding number of the weight defining this tail (Section 4.2 of [[1]](water-waves.pdf)).

Second, it computes rigorously the Newton–Kantorovich bounds $Y$, $Z_1$ and $Z_2$, the residual being evaluated with 384-bit intervals, and verifies the radii polynomial inequalities at the two radii $r^-=1.16\times 10^{-35}$ and $r^+=1.857\times 10^{-7}$. A unique exact wave lies within distance $r^-$ of the approximation, and it is the only solution within distance $r^+$. The script prints the three bounds and the values of the radii polynomial at both radii.

Third, the script verifies that the height and the relative speed on the surface are positive, that the conformal map does not degenerate and that the profile is monotone on a half-period, strictly overhanging and injective. The functions specific to this proof are collected in [`list_fct_proof.jl`](single%20wave%20proof/list_fct_proof.jl).


# Proof of the local bifurcating branch (folder `local_branch`)

Nontrivial waves bifurcate from the branch of flat states through a pitchfork bifurcation, at which the Jacobian of $F$ is singular. The branch is therefore parameterised by $\epsilon$, with $m = \overline{m} - \epsilon^2$ ($\overline{m}$ being the bifurcation value of the mass flux), and the equation is desingularized at the flat state (Section 5 of [[1]](water-waves.pdf)). The approximate branch, stored in [`main_branch/U_local.jld2`](main_branch/U_local.jld2), is a Chebyshev polynomial in $\epsilon$ whose coefficients are themselves cosine Fourier series (`V_cheb` is the approximation of Theorem 9.2, and `W_cheb` is the approximation of Fourier order 24, in rescaled variables, at which the bounds are computed). The function `proof_local_branch` computes the Newton–Kantorovich bounds on 20 subintervals covering $-0.1\leq m\leq\overline{m}$ and verifies the radii $r^-=1.062\times 10^{-6}$ and $r^+=1.15\times 10^{-6}$. The script `main_local_bif.jl` then proves that every wave of the local branch is a graph.

The routines in [`list_fct_branch.jl`](local_branch/list_fct_branch.jl) are also used in the two continuation proofs. In particular, the physical polynomial `V_cheb` has Fourier order 100 and the error made in passing to `W_cheb` is included in the bounds.


# Proof of the global branch at fixed vorticity and its geometric transitions (folder `main_branch`)

The driver [`main_existence_geometry.jl`](main_branch/main_existence_geometry.jl) first proves the local branch and then continues it from $m=-0.1$ down to $m=-1$ at the fixed vorticity $\gamma=-5$.

**1. Existence on the nine segments (Theorem 9.3).** The interval $m\in[-1,-0.1]$ is split into nine segments of width $0.1$. For each segment, an approximate solution — a Chebyshev polynomial of degree 12 in $m$ with cosine-Fourier coefficients (Fourier order 80) — is stored in the files `data/U_01.jld2` to `data/U_09.jld2`, in the rescaled variables. The function `proof_branch` computes the bounds $(Y, Z_1, Z_2)$ uniformly on four subintervals of each segment, and `check_branch_table` verifies the existence and uniqueness radii $r_i^-$, $r_i^+$ of Table 2 of [[1]](water-waves.pdf). Adjacent segments are then *glued* together as soon as the existence ball of one lies in the uniqueness ball of the other, and the first segment is glued in the same way to the local branch at $m=-0.1$, producing a single continuous branch from the flat state down to $m=-1$.

**2. Geometric classification.** On each segment, the script forms the Chebyshev–Fourier expansions of $\xi_x=\mathbb{D}_y a$ and $\xi = x + \mathbb{H} a$ and proves that the height and the relative speed on the surface are positive and that the conformal map does not degenerate. It then classifies the waves — adaptively refining in $m$ only where needed — as graphs for $m\geq-0.6707$, overhanging for $m\leq-0.698$, injective for $m\geq-0.8781$ and self-intersecting for $m\leq-0.8884$, always adding the rigorous a-posteriori error to the approximation before taking the sign.

**3. Certifying the transitions (Theorem 9.4).** On the two remaining intervals $[-0.698,-0.6707]$ and $[-0.8884,-0.8781]$, the function `proof_transition` computes a rigorous enclosure of the parameter derivative $\partial_m \tilde U(m)$ (Lemma 6.5 of [[1]](water-waves.pdf)). This gives positive lower bounds for the mixed derivative $\partial_m \xi_x$, respectively for $\partial_m\xi$, on a spatial window containing the minimum, so that $\min_x \xi_x$ and $\min_x(\xi+\pi)$ are *strictly monotone* in $m$ across these intervals. Consequently the graph $\to$ overhang transition and the injective $\to$ self-intersecting transition each occur **exactly once**, at a mass flux in the first and in the second interval respectively.

**4. Link with the single wave.** Finally, the script verifies that the wave of Theorem 9.1 belongs to the branch. At $m=-0.85$, its existence ball lies in the uniqueness ball of the branch.


# Proof of the surface of global branches (folder `surface_branch`)

In order to treat all vorticities at once (Section 8 of [[1]](water-waves.pdf)), the waves are sought as a two-parameter **surface** of zeros of $F$, in the rescaled variables and with the parameters $(\sigma,\lambda)$ described [above](#steady-water-waves-with-constant-vorticity). The range $0\leq\nu\leq 1/6$ is split into five intervals $I_0,\dots,I_4$ and, for $\nu\in I_j$, the surface is constructed for $0\leq\sigma\leq C_j$, where $C_j$ is a value at which the profile self-intersects (Table 1 of [[1]](water-waves.pdf)). This folder contains the proof for $j=0$, that is for $0\leq\nu\leq 1/25$ and $0\leq\sigma\leq 1/5$. At $g=1$ this corresponds to all vorticities $\gamma\leq-5$, the limiting value $\nu=0$ being included.

This part of the parameter domain is covered by ten *surface cells*. On the **local cell** $0\leq\sigma\leq 1/50$, which contains the flat states $\sigma=0$, the equation is desingularized as for the local branch, with $\sigma=\epsilon^2$. The approximation `U_local.jld2` is a polynomial in $(\epsilon,\lambda)$ with cosine-Fourier coefficients. On the nine **ordinary cells** $i/50\leq\sigma\leq(i+1)/50$, $i=1,\dots,9$, the approximations `data/U_01.jld2` to `data/U_09.jld2` are Chebyshev polynomials of degree 12 in each of the variables $\sigma$ and $\lambda$, with cosine-Fourier coefficients (Fourier orders 32 to 72). Each file also contains the list of the rectangles of the parameter square on which the bounds are evaluated (232 rectangles in total).

The driver `main_existence_geometry.jl` performs the following steps.

**1. Existence on each cell.** On every rectangle, the function `proof_surface` computes the Newton–Kantorovich bounds $(Y, Z_1, Z_2)$ uniformly with respect to the two parameters. On each rectangle the approximate inverse is affine in the parameters, the Taylor remainder being enclosed with interval arithmetic, and the winding number of its tail weight is certified to be zero. The radii polynomial inequalities are then verified at an existence radius $r^-$ and at a uniqueness radius $r^+$ which are common to the cell. This provides a smooth surface of exact solutions over the cell.

**2. Gluing.** Two neighbouring cells are identified along their common edge as soon as the existence ball of one lies in the uniqueness ball of the other. The local cell is glued to the first ordinary cell in the same way, after reconstruction of the state $U$ from the desingularized unknown.

**3. Geometry.** The function `complete_geometry_cover` proves, on every cell, that the height and the relative speed on the surface are positive and that the conformal map does not degenerate. It also proves that the waves of the local cell are graphs, that the profiles are injective for $0\leq\sigma\leq 4/25$ and strictly overhanging at $\sigma=4/25$, and that the conformal profile crosses the trough line at $\sigma=1/5$. For every $\gamma\leq-5$, the first tangential self-contact therefore occurs between these two values of $\sigma$ (Corollary 8.7 of [[1]](water-waves.pdf)).

**4. Link with the branch at fixed vorticity.** At $\nu=1/25$, that is at $\gamma=-5$, the surface is identified with the branch of the folder `main_branch`, by comparing the two solutions at the mass flux $m=-0.1$.

The functions specific to this proof are collected in [`list_fct_surface.jl`](surface_branch/list_fct_surface.jl).


# Extension of the surface and proof of the main theorem (folder `surface_extension`)

This folder extends the surface to $1/25\leq\nu\leq 1/6$, that is to $-5\leq\gamma\leq-\sqrt{6}$, and assembles the five parts of the surface, which proves Theorem 1.1 of [[1]](water-waves.pdf). The four remaining intervals $I_1,\dots,I_4$ are called S1 to S4 in the code and are defined in [`list_fct_extension.jl`](surface_extension/list_fct_extension.jl).

| $j$ | Name in the code | $I_j$ | $O_j$ | $C_j$ | Cells | Rectangles |
|---|---|---|---|---|---:|---:|
| 0 | baseline (folder `surface_branch`) | $[0,1/25]$ | $4/25$ | $1/5$ | 10 | 232 |
| 1 | S1 | $[1/25,1/10]$ | $3/20$ | $19/100$ | 10 | 616 |
| 2 | S2 | $[1/10,13/100]$ | $27/200$ | $17/100$ | 9 | 673 |
| 3 | S3 | $[13/100,3/20]$ | $117/1000$ | $3/20$ | 8 | 965 |
| 4 | S4 | $[3/20,1/6]$ | $1/10$ | $13/100$ | 7 | 2,017 |

For $\nu\in I_j$, the profiles are injective for $0\leq\sigma\leq O_j$, strictly overhanging at $\sigma=O_j$ and self-intersecting at $\sigma=C_j$ (Tables 1 and 6 of [[1]](water-waves.pdf)). In the code, the part of the surface over $I_j$ is called a *strip* and a surface cell is called a *chart*. The local cell is the *local chart* and the ordinary cells are the *panels*.

The file [`data/proof_boxes.jld2`](surface_extension/data/proof_boxes.jld2) contains the endpoints of the 4,271 rectangles of S1 to S4. The approximations are stored in `data/S1` to `data/S4`. As for the first strip, all bounds are recomputed from these approximations.

**1. Proof on a cell.** The function `proof_chart` computes the residual with 160-bit intervals and verifies the bounds $Y,Z_1,Z_2$ on each rectangle. It checks that the rectangles cover the whole parameter square, finds common radii and proves the geometric properties of the waves.

**2. Proof on a strip.** The function `proof_strip` identifies the neighbouring cells, including the local cell, and verifies the two geometric conditions at $O_j$ and $C_j$.

**3. Identification of the five strips.** The function `proof_extension` first runs the computation of `surface_branch`. It then proves the four remaining strips successively. At each common value of $\nu$, the two local branches solve the same desingularized equation at $\epsilon=0$. Comparing their centres and radii identifies the solutions there. By continuation, they agree as long as both are defined.


# Installation and reproducibility

The codes are written in Julia. The versions used for the proofs are specified in [`Project.toml`](Project.toml) and [`Manifest.toml`](Manifest.toml). We use Julia 1.12.3, RadiiPolynomial v0.9.11, IntervalArithmetic v1.0.10, Arblib v1.8.1 and JLD2 v0.6.3.

To recreate the environment, start Julia from the repository root and run

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
```

or, equivalently, from a terminal,

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```


# Utilisation and References

To reproduce a given result, run the corresponding main script from the repository root.

```sh
julia --project=. "single wave proof/main_proof.jl"
julia --project=. local_branch/main_local_bif.jl
julia --project=. main_branch/main_existence_geometry.jl
julia --project=. surface_branch/main_existence_geometry.jl
julia --project=. surface_extension/main_existence_geometry.jl
```

The third command includes the first two proofs. The last command proves the whole surface, including the first strip. All input data are provided in JLD2 format. The scripts display the bounds in the terminal at the end of the computation.

The original computation of the five strips, including the search for the subdivisions and the independent verification, took about 265 CPU-hours. Here the subdivisions are provided in the JLD2 files. To run only part of the proof, the following commands treat, respectively, the local cell and the first ordinary cell of the first strip, the first ordinary cell of S2 and the whole strip S2.

```sh
julia --project=. surface_branch/main_existence_geometry.jl local
julia --project=. surface_branch/main_existence_geometry.jl 1
julia --project=. surface_extension/main_existence_geometry.jl S2 1
julia --project=. surface_extension/main_existence_geometry.jl S2
```

The functions common to the proofs are contained in [`list_fct.jl`](list_fct.jl) for the Fourier operators and the computation of the bounds, [`list_fct_local.jl`](list_fct_local.jl) for the desingularized problem, and [`list_fct_geometry.jl`](list_fct_geometry.jl) for the geometric properties.

The codes are built using the following packages.

- [RadiiPolynomial](https://github.com/OlivierHnt/RadiiPolynomial.jl) for the sequence spaces, operators and radii polynomial.
- [IntervalArithmetic](https://github.com/JuliaIntervals/IntervalArithmetic.jl) for interval computations.
- [Arblib](https://github.com/kalmarek/Arblib.jl) for the strict radii inequalities in extended precision.
- [LinearAlgebra](https://docs.julialang.org/en/v1/stdlib/LinearAlgebra/) for linear algebra.
- [JLD2](https://github.com/JuliaIO/JLD2.jl) for loading the approximations and the subdivisions.


# License and Citation

This code is available as open source under the terms of the [MIT License](http://opensource.org/licenses/MIT).

<details>
<summary>MIT License</summary>

Copyright (c) 2026 matthieucadiot

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

</details>

If you wish to use this code in your publication, research, teaching, or other activities, please cite it using the following BibTeX template.

```
@software{OverhangingWaterWaves.jl,
  author = {Matthieu Cadiot},
  title  = {OverhangingWaterWaves.jl},
  url    = {https://github.com/matthieucadiot/OverhangingWaterWaves.jl},
  note = {\url{https://github.com/matthieucadiot/OverhangingWaterWaves.jl}},
  year   = {2026}
}
```


# Contact

You can contact me at matthieu.cadiot@polytechnique.edu.
