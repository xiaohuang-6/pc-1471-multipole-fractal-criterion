# Field-Theory Criterion for Fractal Operators After Multipole Charge Condensation (`PC-1471`)

## Scope and Relationship to Prior Work

Accepted Physics Commons submission [`#6619`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6619) (Q. Qian, 24 Dec 2026) established the compact gauge-variation charge map $G_{b\alpha}(X)=\sum_u d_{\alpha b}(u)X^u \pmod p$ over $R=\mathbb F_p[X_1^{\pm1},\ldots,X_D^{\pm1}]$, credited Haah (`arXiv:1204.1063v4`, Def. 10 and Thm. 2) for the inclusive torsion criterion (Test 1) and scale recursion, formulated the string-excluding associated-prime tests (Tests 2 and 3) via direction lattices $\Lambda_P=\{u\in\mathbb Z^D:X^u-1\in P\}$, and applied them to Gromov's $(1,1)$ model (`arXiv:1812.05104v1`, Eqs. (108)–(110)) at $p=2,3$.

Here we deliver **five new certified theorems** and a **dynamic primary-source audit** addressing the three open field-theory problems posed in Gromov, *Phys. Rev. X* **9**, 031035 (2019), Sec. V.B (p. 16), together with the Higgsed fractal EFT and torus-degeneracy analysis of Casasola, Delfino, You, Bienzobaz, and Gomes, *Phys. Rev. B* **110**, 195105 (2024) (`arXiv:2406.19275v2`), and the generalized $U(1)$ gauge theories of Bulmash and Barkeshli (`arXiv:1806.01855v1`):

1. **Theorem 1** — An elementary $\mathrm{GL}(D,\mathbb Z)$-UFD criterion replacing projective normalization for all principal ideals in any dimension $D\ge 2$, applied to the entire coprime $(n,m)$ degenerate 2D multipole family of Gromov (`Eqs. (58)–(65)`) under both forward and centered finite differences, arbitrary scale factors $(\ell_1,\ell_2,\ell_3)$, and composite $\mathbb Z_N$.
2. **Theorem 2** — Exact ideal collapse and complete prime-$p$ trichotomy of Gromov's 3D $U(1)$ Haah code (`Eqs. (87)–(92), (99)`), discovering a **non-reduced 2D planon degeneration at $p=3$** with explicit cofactors and closed-form torus GSD for every prime $p$ and system size $L$, contrasted with the smooth-conic strict fractal $(1+X+Y+Z,\,1+XY+YZ+ZX)$ at $p=3$.
3. **Theorem 3** — A general $D\times D$ linear-multipole Smith-normal-form criterion (with pigeonhole bound $D\le p^k-1$), **refuting** the claim of Bulmash and Barkeshli (`arXiv:1806.01855v1`, p. 4, Eq. (12)) that breaking $U(1)$ to any discrete subgroup gives fully mobile excitations (it yields a 2D planon at $p=2$ and a codimension-2 strict fractal at $p=13$ with weight $91^k$), plus the Sierpinski prism model.
4. **Theorem 4** — The Koszul/Bianchi exactness topological-order criterion separating SPT/SSB fractals, topologically ordered planons/lineons, and Type-II strict fractals, and an exact cyclotomic-$\gcd$ torus-degeneracy theorem for `arXiv:2406.19275v2` audited across all $(L_x,L_y)\in[2,64]^2$ (pinpointing missing additive CRT sums across $\{21,42\}^2$).
5. **Theorem 5** — Exact Lucas/multinomial operator-weight laws, analytic strict-monotonicity proofs, and 80-dps `python-flint` Arb certificates bridging discrete $\mathbb Z_p$ fractals to the $U(1)$ 2D-membrane and 3D-volume limits.

---

## Theorem 1 — Principal-Ideal $\mathrm{GL}(D,\mathbb Z)$-UFD Criterion & Gromov's $(n,m)$ Family

### Theorem 1A (Principal-Ideal Affine-Support Criterion)

Let $D\ge 2$, let $p$ be prime, and let $R=\mathbb F_p[X_1^{\pm 1},\ldots,X_D^{\pm 1}]$. Let $f\in R\setminus\{0\}$ be a non-unit with irreducible factorization $f=\text{unit}\cdot\prod_{r=1}^s f_r^{e_r}$. Then the associated primes of $M=R/(f)$ are $\mathcal P=\{(f_1),\ldots,(f_s)\}$. For every irreducible $g\in R$,

$$\Lambda_{(g)}\neq\{0\}\iff \dim\operatorname{aff}(\operatorname{supp}(g))=1.$$

Consequently:
- **Test 3** passes for $R/(f)$ iff some irreducible factor $f_r$ has $\dim\operatorname{aff}(\operatorname{supp}(f_r))\ge 2$.
- **Test 2** passes for $R/(f)$ iff the affine spans $\operatorname{aff}(\operatorname{supp}(f_r))$ are **not** all parallel to a single 1D direction (either some $f_r$ has $\dim\operatorname{aff}\ge 2$, or two distinct factors have non-parallel 1D spans).
- **Test 2 fails** iff $\dim\operatorname{aff}(\operatorname{supp}(f))=1$.

**Proof.** ($\Leftarrow$) If $\operatorname{supp}(g)\subset u_0+\mathbb Z u$ for a primitive vector $u\in\mathbb Z^D\setminus\{0\}$, multiply $g$ by $X^{-u_0}$ to obtain a univariate polynomial $h(t)\in\mathbb F_p[t]$ ($t=X^u$) with $h(0)\neq 0$ and $\deg h\ge 1$. Because $\mathbb F_p[t]/(h(t))$ is finite and $t$ is a unit in it, there exists $m\ge 1$ with $t^m\equiv 1\pmod{h(t)}$, hence $X^{mu}-1\in(g)$ and $mu\in\Lambda_{(g)}\setminus\{0\}$.

($\Rightarrow$) Conversely, let $0\neq w\in\Lambda_{(g)}$, so $g\mid (X^w-1)$ in $R$. Write $w=mu$ with $m\ge 1$ and $u\in\mathbb Z^D$ primitive. Since $u$ is primitive, it extends to a $\mathbb Z$-basis $b_1=u,b_2,\ldots,b_D$ of $\mathbb Z^D$ (a matrix in $\mathrm{GL}(D,\mathbb Z)$), inducing a ring automorphism $R\cong\mathbb F_p[t_1^{\pm 1},\ldots,t_D^{\pm 1}]$ with $t_1=X^u$. In these coordinates $g\mid (t_1^m-1)$. By unique factorization in the UFD $A[t_2^{\pm 1},\ldots,t_D^{\pm 1}]$ over the UFD $A=\mathbb F_p[t_1^{\pm 1}]$, every irreducible factor of $t_1^m-1\in A$ is associate to an element of $A$, i.e., its support lies in a translate of $\mathbb Z u$. Thus $\dim\operatorname{aff}(\operatorname{supp}(g))=1$. $\square$

### Theorem 1B (Gromov's Coprime $(n,m)$ Family — Forward Discretization)

In Gromov's degenerate 2D multipole algebra (`arXiv:1812.05104v1`, Eqs. (58)–(65)), let $\gcd(n,m)=1$ with $n,m\in\mathbb Z\setminus\{0\}$, and choose positive integer lattice scales $(\ell_1,\ell_2,\ell_3)$:

$$D_1=\ell_1 L,\qquad D_2=\ell_2\Delta_x L,\qquad D_3=\ell_3\Delta_y L,\qquad L=n\Delta_x+m\Delta_y.$$

For **any** multiplicative finite-difference realization $(\Delta_x,\Delta_y)$ in $\mathbb Z[X^{\pm 1},Y^{\pm 1}]$, the exact nonlinear syzygy $(D_1/\ell_1)^2 = n(D_2/\ell_2)+m(D_3/\ell_3)$ holds identically over $\mathbb Z[X^{\pm 1},Y^{\pm 1}]$, and whenever $p\nmid\ell_1$ the condensed $\mathbb Z_p$ charge ideal collapses to the principal ideal $I_{n,m,p}=(L\bmod p)$, independent of $\ell_2,\ell_3$. (If $p\mid\ell_1$ and $p\nmid\ell_2,\ell_3$, then $I_{n,m,p}=(\Delta_x,\Delta_y)\cdot L$, introducing the embedded maximal prime $(X-1,Y-1)$ when $\Delta_x=X-1,\Delta_y=Y-1$; the minimal prime $(L)$ is unchanged.)

Under forward discretization $\Delta_x=X-1,\Delta_y=Y-1$ (with $p\nmid\ell_1$), $L=nX+mY-(n+m)$ yields an exact necessary-and-sufficient criterion:
- **Strict fractal (Tests 2 and 3 pass)** $\iff p\nmid nm(n+m)$. (All three vertices $(1,0),(0,1),(0,0)$ survive mod $p$, giving an irreducible noncollinear trinomial.)
- **Pure 1D string (Test 1 only; Tests 2 and 3 fail)** $\iff p\mid nm(n+m)$, with primitive string direction $(0,1)$ if $p\mid n$, $(1,0)$ if $p\mid m$, or $(1,-1)$ if $p\mid(n+m)$.

*Orientation note:* For $(n,m)=(1,1)$ at $p=2$, $L_{1,1}\equiv X+Y=Y(XY^{-1}-1)\pmod 2$, giving Cartesian string direction $(1,-1)$ (orthogonal to the $(1,1)$ label in Gromov's Fig. 5, which plots $+y$ downward).

*Composite $\mathbb Z_N$:* By CRT and the prime-power $\ell$-torsion reduction (as in `#6619`), $M_N$ hosts a strict fractal species iff some prime $p\mid N$ satisfies $p\nmid nm(n+m)$, and all primary components are strictly fractal iff $\gcd(N,nm(n+m))=1$. For $\mathbb Z_4$ and $(1,1)$, $2(X-Y)\equiv 2L_{1,1}\pmod 4$, and in $\mathbb Z_4[z]/(z^2)$ we have $(1+z)^4-1\equiv 0\pmod 4$, matching the binomial lemma.

### Theorem 1C (Discretization Sensitivity — Centered Finite Differences)

Replacing $\Delta_x,\Delta_y$ by centered differences $\Delta_x^{\mathrm{ctr}}=X-X^{-1}$, $\Delta_y^{\mathrm{ctr}}=Y-Y^{-1}$ leaves the continuum multipole algebra and nonlinear syzygy unchanged, yet gives

$$XY\,L^{\mathrm{ctr}}=nY(X^2-1)+mX(Y^2-1)=mXY^2+n(X^2-1)Y-mX.$$

For all coprime $(n,m)$ and all primes $p$ (with $p\nmid\ell_1$), we prove the exact trichotomy:
- **Test 2 FALSE, Test 3 FALSE** (pure 1D string along $\hat x$ or $\hat y$) $\iff p\mid nm$.
- **Test 2 TRUE, Test 3 FALSE** (composite intersection of two non-parallel 1D string ideals) $\iff p\mid(n^2-m^2)$ and $p\nmid nm$.
- **Test 3 TRUE** (strict fractal) $\iff p\nmid nm(n^2-m^2)$.

**Proof.** When $p\mid n$, $XY L^{\mathrm{ctr}}\equiv mX(Y^2-1)$ (direction $(0,1)$); when $p\mid m$, $nY(X^2-1)$ (direction $(1,0)$). Suppose $p\nmid nm$. Then $F(X,Y)=mXY^2+n(X^2-1)Y-mX$ is primitive in $Y$ over $\mathbb F_p[X]$ (since $\gcd(mX,n(X^2-1),-mX)=1$). It is reducible in $\mathbb F_p[X,Y]$ iff its $Y$-discriminant $\Delta_Y(X)=n^2(X^2-1)^2+4m^2X^2=n^2X^4+(4m^2-2n^2)X^2+n^2$ is a square in $\mathbb F_p[X]$ (for $p=2$, $\gcd(n,m)=1$ forces $n\equiv m\equiv 1$ and $F\equiv (X+Y)(XY+1)$ directly). For odd $p$, write $\Delta_Y(X)=(\alpha X^2+cX+\beta)^2$ with $\alpha^2=\beta^2=n^2$; replacing the square root by its negative if needed sets $\alpha=n$ and $\beta=sn$ ($s\in\{\pm 1\}$). The $X^3$-coefficient gives $2nc=0\implies c=0$. The $X^2$-coefficient gives $2sn^2=4m^2-2n^2$: $s=-1$ forces $4m^2=0$ (contradicting $p\nmid m$), while $s=+1$ forces $4(m^2-n^2)=0\implies p\mid(n^2-m^2)$. Conversely, when $m\equiv\pm n\pmod p$, $F\equiv n(X\pm Y)(XY\mp 1)\pmod p$ splits into orthogonal string factors of directions $(1,-1)$ and $(1,1)$. When $p\nmid nm(n^2-m^2)$, $F$ is irreducible with noncollinear support, so Theorem 1A gives Test 3 TRUE. $\square$

In particular, for Gromov's $(1,1)$ model, switching from forward to centered differences **flips Test 2 from FALSE to TRUE (while keeping Test 3 FALSE) at $p=2$**, and **flips Test 3 from TRUE to FALSE at every odd prime $p$**! Verified exhaustively across all coprime $1\le n,m\le 6$ and $p\in\{2,3,5,7,11,13\}$ in `scripts/prove_theorem_1.py`.

---

## Theorem 2 — Complete Prime-$p$ Classification of Gromov's 3D $U(1)$ Haah Code

From Gromov `arXiv:1812.05104v1`, Eqs. (87)–(92), (99), and Fig. 3(a)–(b) (matching Bulmash–Barkeshli `arXiv:1806.01855v1`, Eq. (3) and Figs. 1–2), define in $\mathbb Z[X^{\pm 1},Y^{\pm 1},Z^{\pm 1}]$:

$$f_1=(X-1)+(Y-1)+(Z-1),\quad f_2=(X-1)^2+(Y-1)^2+(Z-1)^2,\quad f_3=(X-1)(Y-1)+(Y-1)(Z-1)+(Z-1)(X-1),$$

together with $g_2=XY+YZ+ZX-3=f_3+2f_1$ and $f_{2b}=X^2+Y^2+Z^2-3=f_2+2f_1$. Setting $x=X-1,y=Y-1,z=Z-1$:
1. **Exact $\mathbb Z$-syzygy & universal mod-$p$ collapse.** Over $\mathbb Z$, $f_1^2=f_2+2f_3$. Hence $(f_1,f_2)_{\mathbb Z}\subsetneq(f_1,f_3)_{\mathbb Z}$ (witnessed at $(1,1+t,1-t)$ where $f_1=0,f_2=2t^2,f_3=-t^2$). Modulo **every** prime $p$, however,

   $$(f_1,f_2,f_3)=(f_1,f_3)=(f_1,g_2)=(f_1,g_2,f_{2b}).$$

   For $p=2$, $f_2\equiv f_1^2\in(f_1)$. For every odd prime $p$, $2\in\mathbb F_p^\times$, so $f_3=\frac12(f_1^2-f_2)\in(f_1,f_2)$ and $f_2=f_1^2-2f_3\in(f_1,f_3)$. In particular, at $p=3$, $f_2\equiv f_1^2+f_3\in(f_1,f_3)$: although $f_1,f_2,f_3$ are linearly independent as $\mathbb F_3$-vector-space basis patterns (cf. Gromov p. 14), $f_2$ is redundant in the Laurent ideal.

2. **Exact prime-$p$ trichotomy.** Substituting $z=-x-y$ into $f_3=xy+yz+zx$ yields

   $$I_p=(x+y+z,\;x^2+xy+y^2)=(x+y+z,\;(x-\omega y)(x-\omega^2 y)),$$

   where $\omega^2+\omega+1=0$. (Its symmetric conic matrix over $\mathbb Q$ has determinant $0$ identically.)
   - **$p=3$ (non-reduced 2D planon degeneration):** $\omega=1$, so $x^2+xy+y^2\equiv (x-y)^2=(X-Y)^2\pmod 3$. Thus $I_3=(X+Y+Z,\,(X-Y)^2)$ is **non-reduced** (primary, not prime) with radical $\sqrt{I_3}=(X-Y,Y-Z)$ and $\Lambda_{\sqrt{I_3}}=\{(a,b,c)\in\mathbb Z^3:a+b+c=0\}$ ($\operatorname{rank}=2$). **Both Tests 2 and 3 fail.** While $X-Y\notin I_3$ and $X^2-Y^2\notin I_3$, the length-3 planon transport moves lie explicitly in $I_3$:

     $$(X^2-Y^2)f_1-(X-Y)g_2\equiv X^3-Y^3\pmod 3,\qquad (X^2-Y^2+X-Y)f_1-(X-Y)f_3\equiv X^3-Y^3\pmod 3,$$

     and symmetrically for $Y^3-Z^3$.
   - **$p=2$ or $p\equiv 2\pmod 3$:** $x^2+xy+y^2$ is irreducible over $\mathbb F_p$, so $I_p$ is a single prime ideal splitting over $\mathbb F_{p^2}$ into two conjugate lines $P_\pm: (X,Y,Z)=(1+\omega^{\pm 1}t,\,1+t,\,1+\omega^{\mp 1}t)$. Since $3\not\equiv 0\pmod p$, the three linear forms $1+\omega^{\pm 1}t, 1+t, 1+\omega^{\mp 1}t$ vanish at three distinct points in $\mathbb F_{p^2}$, forcing $\Lambda_{I_p}=\{0\}$ (**Test 3 passes**; $p=2$ is Haah's cubic code charge ideal).
   - **$p\equiv 1\pmod 3$ ($p=7,13,19,\ldots$):** $\omega\in\mathbb F_p$, so $I_p=P_+\cap P_-$ splits over $\mathbb F_p$ into two distinct rational-line primes, each with three distinct poles and $\Lambda_{P_\pm}=\{0\}$ (**Test 3 passes**, two irreducible fractal species).

3. **Contrast with the shifted naive code $(1+X+Y+Z,\,1+XY+YZ+ZX)$ at $p=3$.** Eliminating $X=-1-Y-Z$ yields the quadratic $Y^2+YZ+Z^2+Y+Z-1=0$ whose symmetric matrix over $\mathbb F_3$ has determinant $\not\equiv 0\pmod 3$ (a **smooth** projective conic). Its intersections with $X=0$, $Y=0$, $Z=0$ are pairwise disjoint (at $X=Y=0$, $Z=-1$ and $1+XY+YZ+ZX=1\neq 0$), so the divisors of $X/W,Y/W,Z/W$ have disjoint zero supports, immediately forcing $\Lambda_P=\{0\}$ (**strict fractal at $p=3$**).

4. **Exact closed-form torus GSD** for the 2-generator CSS code $\sigma_X=(f_1,g_2)$, $\sigma_Z=(g_2^\dagger,-f_1^\dagger)$ on the $L\times L\times L$ torus ($\log_p\mathrm{GSD}=2\dim_{\mathbb F_p}(R_L/I_p)$):
   - **$p=3$:** Write $Y=X-u$ with $u^2=0$. Then $Y^L-1\equiv -LuX^{L-1}$ and $(-X-Y)^L-1\equiv LuX^{L-1}$ given $X^L=1$. Thus $u=0$ is forced iff $3\nmid L$, giving

     $$\log_3\mathrm{GSD}(L,L,L)=\begin{cases}2L,&3\nmid L,\\4L,&3\mid L.\end{cases}$$

   - **$p\neq 3$:** Over $K=\mathbb F_p(\omega)$, $P_++P_-=(x,y,z)$ has $\dim_K(R_L/(P_++P_-))=1$ for every $L\ge 1$, and $I_p=P_+\cap P_-$ is radical. The Mayer–Vietoris exact sequence $0\to R_L/I_p\to R_L/P_+\oplus R_L/P_-\to K\to 0$ gives

     $$\log_p\mathrm{GSD}(L,L,L)=2\Bigl(2\deg\gcd_{K}\bigl((1+t)^L-1,\,(1+\omega t)^L-1,\,(1+\omega^2 t)^L-1\bigr)-1\Bigr).$$

     In particular, for $L=p^k$ ($p\neq 3$), $(1+\alpha t)^{p^k}-1=\alpha^{p^k}t^{p^k}$, so $\log_p\mathrm{GSD}(p^k,p^k,p^k)=2(2p^k-1)$.

---

## Theorem 3 — Linear-Multipole SNF Criterion, Bulmash–Barkeshli Eq. (12) Refutation & Sierpinski Prism

### Theorem 3A (General $D\times D$ Linear-Multipole Criterion)

Let $A\in\mathbb Z^{D\times D}$ define $D$ elementary charge operators $D_r=\sum_{j=1}^D A_{rj}(X_j-1)$ in $R=\mathbb F_p[X_1^{\pm 1},\ldots,X_D^{\pm 1}]$, and let $k=\operatorname{corank}_{\mathbb F_p}(A)$.
- If $k=0$ ($p\nmid\det A$), then $I_p=(X_1-1,\ldots,X_D-1)$ and all charges are fully $D$-dimensionally mobile.
- If $k\ge 1$, choose $V\in\mathbb F_p^{D\times k}$ whose columns span $\ker_{\mathbb F_p}(A)$, with rows $v_1,\ldots,v_D\in\mathbb F_p^k$. Then $I_p$ is a prime ideal of Krull dimension $k$ with $R/I_p\cong\mathbb F_p[t_1,\ldots,t_k]$ localized at the affine-linear forms $\ell_j(t)=1+\langle v_j,t\rangle$. Two non-constant forms $\ell_j,\ell_{j'}$ are associates in $\mathbb F_p[t_1,\ldots,t_k]$ iff $v_j=v_{j'}$ (comparing constant terms). By UFD factorization,

  $$\operatorname{rank}\Lambda_{I_p}=D-\bigl|\{v_j:v_j\neq 0\}\bigr|.$$

  Hence **strict fractal ($\Lambda_{I_p}=\{0\}$) $\iff k\ge 1$ and all $D$ rows $v_1,\ldots,v_D\in\mathbb F_p^k$ are nonzero and pairwise distinct.** In particular, by the pigeonhole principle, no strict fractal is possible when $D>p^k-1$.

### Theorem 3B (Refutation of Bulmash–Barkeshli `arXiv:1806.01855v1`, Eq. (12))

For $\rho=(3\partial_x-\partial_z)E_1+(3\partial_y-\partial_x)E_2+(3\partial_z-\partial_y)E_3$ on the cubic lattice (verified directly against Fig. 5 at 250 DPI),

$$A=\begin{pmatrix}3&0&-1\\-1&3&0\\0&-1&3\end{pmatrix},\qquad \det A=26=2\cdot 13,\qquad \operatorname{SNF}(A)=\operatorname{diag}(1,1,26).$$

Thus the rhombohedral sublattice has index $[\mathbb Z^3:A\mathbb Z^3]=26$, and the claim on p. 4 ("fully mobile excitations upon breaking the $U(1)$ gauge symmetry down to any discrete subgroup") **fails at both $p=2$ and $p=13$** (and every composite $N$ with $\gcd(N,26)>1$):
- $p\notin\{2,13\}$: $k=0$, fully 3D mobile.
- $p=2$: $k=1$, $v=(1,1,1)$ (all equal), $\operatorname{rank}\Lambda=2$ — **2D planon** ($\dim R_L/I_2=L$ for all $L$).
- $p=13$: $k=1$, $v=(9,3,1)$ (all nonzero and pairwise distinct mod $13$), $\Lambda_{I_{13}}=\{0\}$ — **strict codimension-2 fractal**! Moreover $D_1+3D_2+9D_3\equiv 0\pmod{13}$, so $(D_2,D_3)$ is an exact 2-generator regular sequence with $I_{13}=(3Y-X-2,\,3Z-Y-2)$ and Koszul-exact CSS realization ($\log_{13}\mathrm{GSD}(L)=2\deg\gcd_{\mathbb F_{13}}((1+t)^L-1,(1+9t)^L-1,(1+3t)^L-1)$, equal to $2L$ at $L=13^k$). Acting with $(3X-Z-2)^{13^k-1}$ leaves 3 corner charges $(-2,+3,-1)$ at $(0,0,0),(13^k,0,0),(0,0,13^k)$ across $\binom{14}{2}^k=91^k$ occupied sites.
- *Sign-flip companion:* Changing $-$ to $+$ gives $\det A_+=28=2^2\cdot 7$, which fails similarly at $p=2$ (2D planon) and $p=7$ (strict fractal, $v=(1,2,4)$).

### Theorem 3C (Sierpinski Prism Model)

For `arXiv:1806.01855v1`, Figs. 3–4, $I_p=(Z-1,\,(X-1)(Y-1)+(Y-1)+1)=(Z-1,\,XY-X+1)$ is prime for every prime $p$. Because $Z-1\in I_p$ while $Y=(X-1)/X$ has three distinct zeros/poles $\{0,1,\infty\}$ mod $p$, we obtain $\Lambda_{I_p}=\mathbb Z(0,0,1)$ ($\operatorname{rank}=1$) and $\Lambda_{I_p}\cap(\mathbb Z^2\times\{0\})=\{0\}$ for **all** primes $p$: exact hybrid mobility (mobile along $\hat z$, strictly fractal in $xy$).

---

## Theorem 4 — Koszul Exactness (Topological Order) & Torus Audit of `arXiv:2406.19275v2`

### Theorem 4A (Length-2 Koszul Exactness vs Codimension-1 SPT/SSB)

In $R=\mathbb F_p[X_1^{\pm 1},\ldots,X_D^{\pm 1}]$, a 2-generator CSS model $\sigma_X=(f_1,f_2)$, $\sigma_Z=(f_2^\dagger,-f_1^\dagger)$ with $\gcd(f_1,f_2)=1$ forms a length-2 regular sequence whose Koszul complex

$$0\longrightarrow R\xrightarrow{\binom{-f_2}{f_1}}R^2\xrightarrow{(f_1,f_2)}R\longrightarrow R/(f_1,f_2)\longrightarrow 0$$

is exact at $R^2$ (since $f_1 a+f_2 b=0$ with $\gcd(f_1,f_2)=1$ implies $f_2\mid a$ and $a=-f_2 c,b=f_1 c$). By Haah (`arXiv:1204.1063v4`, Prop. 3.2), $\ker\sigma_X=\operatorname{im}\sigma_Z^\dagger$ rules out all local logical operators, certifying stability against arbitrary local (multipole-breaking) perturbations — i.e., genuine **topological order**. Combined with $\Lambda_P=\{0\}$ vs $\Lambda_P\neq\{0\}$, this yields a clean algebraic classification separating codimension-1 SPT/SSB fractals (Gromov 2D $(1,1)$ $p=3$, 2D Newman–Moore), topologically ordered planon/lineon phases (Gromov 3D $U(1)$ Haah $p=3$, BB Eq. (12) $p=2$, TD model `2406.19275v2`, Sierpinski prism), and Type-II topologically ordered strict fractals (Haah $\mathbb Z_2$ code, Gromov 3D $U(1)$ Haah $p\ge 5$, shifted naive Haah $p=3$, BB Eq. (12) 2-gen $p=13$).

### Theorem 4B (Exact Torus GSD & Audit of `arXiv:2406.19275v2` Table I)

The Triangular Dipyramid (TD) model (`arXiv:2406.19275v2`, Eq. (2.1)) and its Higgsed fractal $U(1)$ EFT (Eq. (9.1): $\Phi_{\vec r}\Phi_{\vec r+\hat e_1}\Phi_{\vec r+\hat e_2}$ and $\Phi_{\vec r}^\dagger\Phi_{\vec r+\hat e_3}$) yield $I_p=(1+X+Y,\,Z-1)$, which is codimension-2 exact with $\Lambda_{I_p}=\mathbb Z(0,0,1)$ and planar strict fractality. On an $L_x\times L_y\times L_z$ torus at $p=2$, the space of torus-periodic fractal membrane symmetries has dimension equal to $\dim_{\mathbb F_2}\mathbb F_2[X,Y]/(X^{L_x}-1,Y^{L_y}-1,1+X+Y)$, giving (independent of $L_z$)

$$\log_2\mathrm{GSD}_{\mathrm{TD}}(L_x,L_y)=2\deg\gcd_{\mathbb F_2}\bigl(X^{L_x}-1,\,(1+X)^{L_y}-1\bigr).$$

Auditing `arXiv:2406.19275v2` across all $(L_x,L_y)\in[2,64]^2$ (3,969 pairs) with both $k_x,k_y$ building blocks and $x\leftrightarrow y$ symmetry:
- Matches on **all worked examples** (`24x6 -> 8`, `30x20 -> 16`, `15x5 -> 8`, `15x15 -> 28`, `14x7 -> 12`, `24x24 -> 32`).
- **Overstatement on p. 10 (after Eq. (3.17)):** the literal statement that $L\neq 2^n-2^m$ implies a unique ground state fails at composite multiples such as $L=9,18,21,35,42,45,51$ (subsequently recovered for single building blocks on p. 13).
- **Table I additive CRT omission:** even with single building blocks and $x\leftrightarrow y$ symmetry, Table I undercounts all four pairs in $\{21,42\}^2$: **`(21, 21)`** (`16` vs `12`), **`(21, 42)`** (`16` vs `12`), **`(42, 21)`** (`16` vs `12`), and **`(42, 42)`** (`32` vs `24`). For $L_x=L_y=21$, $\gcd_{\mathbb F_2}(X^{21}-1,(1+X)^{21}-1)=(X^2+X+1)(X^6+X^5+X^4+X^3+X^2+X+1)=\Phi_3(X)\Phi_7(X)$ decomposes additively into a period-3 subspace (nullity $2$) and a period-7 subspace (nullity $6$), giving total nullity $2+6=8$ and $\log_2\mathrm{GSD}(21,21)=16$. Verified directly by $\mathbb F_2$ transfer-matrix rank in both `flint.nmod_mat` and ISO C++17 (explicit 8-vector basis stored in `data/results_t4.json`).

---

## Theorem 5 — Exact Lucas/Multinomial Operator-Weight & Fractal-Dimension Scaling Laws

1. **Exact operator weights.** For any prime $p$ and any noncollinear 3-term polynomial $f=\sum_{i=1}^3 c_i X^{e_i}$ with $c_i\not\equiv 0\pmod p$ (covering every Gromov $(n,m)$ forward-diff model with $p\nmid nm(n+m)$ and BB Eq. (12) at $p=13$), the Frobenius product $f^{p^k-1}=\prod_{j=0}^{k-1}f(X^{p^j})^{p-1}$ satisfies $f^{p^k-1}f=\sum_i c_i^{p^k}X^{p^k e_i}$ (three corner charges separated by $p^k$). Because the $k$-digit base-$p$ expansions of exponents in $[0,p-1]^2$ with $a+b\le p-1$ produce no carries and every simplex trinomial coefficient satisfies $\binom{p-1}{a}\binom{p-1-a}{b}\equiv(-1)^{a+b}\binom{a+b}{b}\not\equiv 0\pmod p$ (since $a+b\le p-1<p$), the exact occupied-site count is

   $$W_k(p)=\binom{p+1}{2}^k=\left(\frac{p(p+1)}{2}\right)^k,\qquad d_f(p)=\frac{\ln\binom{p+1}{2}}{\ln p}=1+\frac{\ln((p+1)/2)}{\ln p}.$$

   Analogously, for any noncoplanar 4-term tetrahedral operator $f_1=X+Y+Z-3$ ($p\neq 3$ in Gromov's 3D $U(1)$ Haah code),

   $$W_k^{\mathrm{tet}}(p)=\binom{p+2}{3}^k,\qquad d_f^{\mathrm{tet}}(p)=\frac{\ln\binom{p+2}{3}}{\ln p}=1+\frac{\ln((p+1)/2)}{\ln p}+\frac{\ln((p+2)/3)}{\ln p}.$$

   (At $p=3$, $-3\equiv 0\pmod 3$ collapses $f_1$ to 3 terms, giving $6^k$ for $f_1^{3^k-1}$, even though single charges move via $O(1)$-weight planon steps by Theorem 2.)

2. **Strict monotonicity & $U(1)$ limits.** For $x\ge 2$, $d_f'(x)=g(x)/(x(x+1)\ln^2 x)$ where $g(x)=x\ln x-(x+1)\ln((x+1)/2)$ satisfies $g'(x)=\ln(2x/(x+1))>0$ for all $x>1$ and $g(2)=\ln(32/27)>0$; thus $d_f(x)$ strictly increases toward $2$ as $p\to\infty$, with $d_f(p)=2-\frac{\ln 2}{\ln p}+\frac{1}{p\ln p}+O(p^{-2}/\ln p)$. Likewise, the third term in $d_f^{\mathrm{tet}}(x)$ has numerator $k(x)=x\ln x-(x+2)\ln((x+2)/3)$ with $k'(x)=\ln(3x/(x+2))>0$ for $x>1$ and $k(2)=\ln(81/64)>0$, so $d_f^{\mathrm{tet}}(x)$ strictly increases toward $3$, with $d_f^{\mathrm{tet}}(p)=3-\frac{\ln 6}{\ln p}+\frac{3}{p\ln p}+O(p^{-2}/\ln p)$. This quantitatively links discrete $\mathbb Z_p$ fractal operators to the 2D-sheet / 3D-volume barriers of the $U(1)$ limit (`arXiv:1806.01855v1`).

All weights and corner targets are verified by explicit sparse polynomial multiplication in both `flint.nmod_mpoly` and ISO C++17 (`cpp/verify_pc1471.cpp`); all dimensions are certified with 80-dps `python-flint` Arb intervals and cross-checked against 80-dps `mpmath` and C++17 `long double`.

---

## Dynamic Primary-Source Audit Summary

`scripts/audit_literature.py` evaluates 10 `checked_by_calculation` claims (zero hardcoded booleans; **5 flagged**):
- **AUD-01 (FLAG):** `arXiv:1806.01855v1` Eq. (12) / p. 4 fails at $p=2$ (2D planon) and $p=13$ (strict fractal, weight $91^k$).
- **AUD-02 (FLAG):** `arXiv:1812.05104v1` p. 14 $\mathbb Z_3$ Haah code has $f_2\equiv f_1^2+f_3\in(f_1,f_3)$ and degenerates to a non-reduced 2D planon.
- **AUD-03 (FLAG):** `arXiv:2406.19275v2` p. 10 literal claim after Eq. (3.17) omits composite building-block sizes (`9, 18, 21, 35, 42, 45, 51`).
- **AUD-04 (FLAG):** `arXiv:2406.19275v2` Table I omits additive CRT sums across $\{21,42\}^2$ (`(21,21), (21,42), (42,21)`: `16` vs `12`; `(42,42)`: `32` vs `24`).
- **AUD-05 (FLAG):** `arXiv:1812.05104v1` Fig. 5 labels the $(1,1)$ $\mathbb Z_2$ hopping direction in a $+y$-downward grid; in standard Cartesian coordinates for $L_{1,1}=X+Y-2$, the string vector is $(1,-1)$.

Unflagged passing checks cover Gromov Eqs. (108)–(110), Gromov Eq. (92), the 6 worked benchmark sizes of `arXiv:2406.19275v2`, Haah's $\mathbb Z_2$ cubic code exactness/degeneracy, and `#6619`'s $6^k$ operator weight. Seven contextual references are recorded separately under `manual_reading_only`.
