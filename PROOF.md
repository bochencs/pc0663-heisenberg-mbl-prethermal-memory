# PC-663 | Proof of volume-uniform prethermal memory

## Model and main theorem

Take an open chain of even length $L\ge2$, with $\hbar=1$, $S_j^\alpha=\sigma_j^\alpha/2$ (Pauli matrices) and independent identically distributed fields $h_j\sim\mathrm{Unif}[-W,W]$. The isotropic spin-$1/2$ Hamiltonian is

$$
H=\sum_{j=1}^{L-1}(S_j^x S_{j+1}^x+S_j^y S_{j+1}^y+S_j^z S_{j+1}^z)+\sum_{j=1}^L h_j S_j^z.
$$

Write $S^z_{\rm tot}=\sum_j S_j^z$. The infinite-temperature canonical average is exactly $\tau(A)=\langle A\rangle_{S^z=0}=\operatorname{Tr}_{S^z_{\rm tot}=0}(A)/\binom{L}{L/2}$. With $A(t)=e^{itH}Ae^{-itH}$ and $Z=2S_j^z$, define

$$
\overline C_j(T)=\frac1T\int_0^T 4\,\langle S_j^z(t)S_j^z(0)\rangle_{S^z=0}\,dt
=\frac1T\int_0^T\tau(Z(t)Z)\,dt.
$$

**Prethermal memory.** For sufficiently large $W$, uniformly in $L,j$ and $0<T\le T^*=\exp(10^{-5}\log^2 W)$ (natural logarithms),

$$
\mathbb E\,\overline C_j(T)=1-\frac{d_j L}{4(L-1)}\frac{\pi}{W}
+O\!\left(W^{-1.04}+(WT)^{-1}\right).
$$

Here $\mathbb E$ averages the fields, $d_j\in\{1,2\}$ counts incident bonds (one at either end), and $L/(L-1)$ is the exact canonical enhancement of the leading loss. Along a bulk sequence $j\to\infty$ and $L-j\to\infty$, this gives

$$
1-\frac{\pi}{2W}+O\!\left(W^{-1.04}+(WT)^{-1}+L^{-1}\right),
$$

with the sharper size error $O(1/(WL))$ once $d_j=2$. The window grows faster than every power of $W$ but is finite at fixed disorder. This does **not** settle thermodynamic stability or instability of many-body localization.

## Dynamical replacement

Set $C(T)=\overline C_j(T)$, $d=d_j$, $r=\lfloor 0.001\log W\rfloor$ and $\operatorname{sinc}(x)=\sin(x)/x$ with value one at zero. On diagonal functions $\tau$ averages uniformly over balanced strings $s_i=\pm1$. For $e=(a,a+1)$ put missing spins equal to zero and define

$$
\delta_e=h_a-h_{a+1}+(s_{a-1}-s_{a+2})/2,\qquad
g_T(u)=\frac{1-\operatorname{sinc}(T\sqrt{1+u^2})}{1+u^2},\qquad
F_e(T)=\tau\big(\mathbf1_{s_a\ne s_{a+1}}g_T(\delta_e)\big).
$$

The stronger assertion controls the sample-dependent error **before** averaging over disorder:

$$
\mathbb E\sup_{0<T\le T^*}\left|1-C(T)-\sum_{e\ni j}F_e(T)\right|=O(W^{-1.04}).\tag{1}
$$

In particular, even at short times,

$$
\mathbb E C(T)=1-\frac{dL}{4(L-1)W}\int_{\mathbb R}g_T(u)\,du+O(W^{-1.04}).\tag{2}
$$

If $\max(j-1,L-j)\le r$, both statements extend to all positive times and the Cesàro limit. This covers every fixed length eventually as $W$ grows.

## Proof

### 1. One small direction, not one small level spacing

Take the interval B of radius r clipped at the ends, n=|B|, N=2^n, M=3^n. Work on its **full** spin space before embedding into the sector. N=O(W^.0014), M=O(W^.0022). Put D=W^.36, b=W^(-.08). Label every nonzero ternary vector v in the box modulo overall sign. These include all differences of field energies. A direction is small when |v·h|≤D.

Two distinct directions have a two-column minor of absolute determinant ≥1. Conditioning on the other fields bounds the probability of two small directions by M²(D/W)² after a union bound. Also discard any pair of distinct classical configurations with diagonal energy difference below b in absolute value, including the ZZ term. That difference is v·h+k/2 with |k|≤n. Conditioning on one field costs at most b/W per shift. Total discarded probability is

    O(M² W^(-1.28) + n M W^(-1.08)) = O(W^(-1.07)).

Both loss and proposed sum are bounded by constants, uniformly in time. The probability of any small direction is ≤MD/W. None of these estimates requires independence of overlapping resonances.

### 2. Analytic local pinching

On retained samples group configurations related by the unique small direction, leaving others single. Each group has size ≤2: a binary configuration cannot move both ways along a nonzero ternary direction. With no small direction use singletons. If the small direction is a nearest-neighbor exchange, keep that bond's exchange in H₀ along with all fields and ZZ. Otherwise H₀ is diagonal. Write H_B=H₀+V; V contains every remaining exchange. It has **zero block inside each group**. In a retained exchange pair the nonconstant part of H₀ is (δ σ_z+σ_x)/2, so the split is sqrt(1+δ²). In other pairs it is ≥b. Distinct groups' spectra are separated by ≥D-n-2≥D/2 by the classical separation and the norm of the retained exchange.

Give each term in V a separate complex multiplier of modulus ≤ρ=W^.12, calling the sum U. Around each eigenvalue of H₀ use a circle of radius b/4. On its group complement the perturbed resolvent has norm O(1/D) by Neumann expansion since ||U||≤nρ. The Schur correction on the group is O(n²ρ²/D)=o(b), with no linear term. Block inversion gives full resolvent norm O(1/b) on the circle (off-diagonal factors O(nρ/D)). Thus the contour projections P_k are holomorphic, rank one by continuation, and bounded by a universal constant throughout the polydisc. Define

    Q = sum_k P_k Z P_k,       Q₀ = Q at zero multipliers.

At physical multipliers Q commutes with H_B, preserves magnetization and is a norm contraction applied to Z. Throughout the polydisc ||Q||≤const N. Setting all multipliers equal, the first derivative of each projection at zero has norm O(n/D): the first-order reduced resolvent acts only outside its group since V has no intragroup block. Cauchy's estimate for degrees ≥2 now gives at physical coupling

    ||Q-Q₀|| ≤ const N (n/D + ρ^(-2)).                                  (3)

With no small direction let m=min_v |v·h|>D. Ordinary isolated-eigenvalue contours of radius m/4 instead give ||Q-Z||≤const N n/m by the resolvent identity, since Q₀=Z. By dyadic summation using P(m≤x)≤Mx/W, the expected squared bound on this event is O(N² n² M/(WD)).

### 3. Why the box boundary does not spoil the estimate

Consider a Taylor monomial in the independent multipliers; set all variables outside its support to zero. On a side reaching an artificial cut there are r edges from j to the box endpoint. If degree < floor(r/4), even including the one always-on exchange, there must be a strictly intervening site with neither incident exchange active: each active edge covers at most two sites. Its Z is conserved. Conditional on that spin, the restricted box Hamiltonian is a tensor sum of left and right Hamiltonians, since the only remaining crossing terms are diagonal bonds to the fixed spin. For real multipliers near zero the spectrum is simple. Pinching Z therefore acts as identity on the far factor: sum the product eigenprojections over that factor. This holds in both frozen-spin sectors. Differentiating shows that the monomial coefficient acts trivially on the endpoint. This argument uses the full box space, not a tensor factorization of the balanced sector.

Hence after collapsing variables to one, all degrees below floor(r/4) commute with the exterior bonds. On collapsing, the one-variable Cauchy estimate bounds each total-degree coefficient as a whole, without a count of monomials. It bounds the remaining tail by O(N ρ^(-floor(r/4))). Only two norm-bounded exterior bonds matter. At physical coupling,

    ||[H,Q]|| ≤ const N ρ^(-floor(r/4)) =: ε,   T∗ ε = o(W^(-k))

for every fixed k, since .12×.001/4>.00001. With no artificial cut ε=0. All operators extend by identity outside B.

### 4. Reduction to the rotating part

Use the normalized sector Hilbert–Schmidt inner product and self-adjoint superoperator A=[H,·]. Let f_T(x)=1-sinc(Tx). Then 1-C(T)=〈Z,f_T(A)Z〉 by trace symmetry. We have 0≤f_T≤2 and ||f_T(A)Q||₂≤T ε by averaging 1−cos(tA) and using the commutator bound. Self-adjointness moves f_T(A) onto Q in either cross term; both Z and Q have sector norm at most one. Thus replacing both Z's by R=Z-Q costs O(T ε), **not** O(T||Q-Q₀||). On the no-small event use the squared estimate of §2. On the one-small event (3) gives

    E[1_one-small,retained ||R-R₀||₂²] = O(M W^(-.64) N² (n/D+ρ^(-2))²)
                                         = O(W^(-1.11)),   R₀=Z-Q₀.

R₀ vanishes unless the retained exchange touches j. In that case it is the off-diagonal part of ±σ_z in the pair eigenbasis, zero on parallel spins. Its squared norm is τ(1_antiparallel/(1+δ²)). The field difference density is ≤1/(2W), so E||R₀||₂² on retained samples is O(1/W). Cauchy–Schwarz bounds the expected cross error by O(W^(-1.055)), uniformly even with the time supremum. Any incident bond not small contributes at most O(D^(-2)) pointwise and O(1/(WD)) in expectation by integrating the Lorentzian tail. The same tail estimate lets us drop samples for the rotating-part calculation with |h_a-h_{a+1}|>D/10, bounding both quadratic forms by twice the squared norm there.

### 5. Uniform Cesàro line shape, without a secular phase error

It remains to treat the retained incident exchange with field difference ≤D/10 in modulus. Write R₀ as at most eight operators X: condition on the two outside neighbor spins and split into the two ordered off-diagonal transitions of that dimer. They are orthogonal in sector trace, have norm ≤1 and obey [H₀,X]=ωX, with 1≤|ω|=sqrt(1+δ²)≤D/5. Their support stays away from artificial cuts for sufficiently large W. In particular [H,X]-ωX=[V,X]=Y, with ||Y||≤2n. Y has only intergroup matrix elements because X is group diagonal and V is group off-diagonal.

In the box eigenbasis of H₀ set K_pq=−Y_pq/(E_p−E_q−ω) across groups and zero otherwise. The denominator has modulus ≥D/4; the crude bound ||K||≤8Nn/D suffices. K preserves box magnetization. Extending to the full chain gives

    ||(A−ω)(X+K)||₂ ≤ const (n+1)||K||,

since only V and the exterior bonds remain in the error. For every real x and |ω|≥1,

    |f_T(x)−f_T(ω)| ≤ 4 |x−ω|,

uniformly in T: use boundedness beyond distance |ω|/2 and |x f'_T(x)|≤2 inside. Spectral calculus applied to X+K, then subtracting K, gives ||(f_T(A)−f_T(ω))X||₂=O(N n²/D). This only costs O(M W^(-.64) N n²/D) if one uses the event probability alone, **not sufficient**. Instead pair with R₀, whose norm is ≤const/(1+|h_a−h_{a+1}|). Integrating that factor costs O(log W/W), giving O(N n² log W/(WD)). Orthogonality now leaves exactly F_e(T). All bounds precede averaging the supremum. This proves (1); with ε=0 the time-uniform result passes to the finite-dimensional Cesàro limit.

### 6. Coefficient and limits

For clarity, in the ordered antiparallel basis the internal longitudinal bond contributes the scalar $-1/4$, the exchange amplitude is $1/2$ and the two exterior bonds supply the indicated shift in $\delta_e$. The flip probability is $\sin^2(t\sqrt{1+\delta_e^2}/2)/(1+\delta_e^2)$. A flip changes the normalized product from one to minus one, so twice this probability averages to $g_T(\delta_e)$. Parallel states do not flip. There is no additional orientation factor:

$$
\tau(\mathbf1_{s_a\ne s_{a+1}})=\frac{2\binom{L-2}{L/2-1}}{\binom{L}{L/2}}=\frac{L}{2(L-1)}.
$$

The exact difference density is (2W−|x|)_+/(4W²). After any shift of modulus ≤1, replacing it by 1/(2W) in the integral against g_T costs O(log W/W²), by splitting at 2W and using 2/(1+u²). Indeed the density discrepancy is at most min(1/(2W), (|u|+1)/(4W²)); condition on the spins before integrating. This proves (2). The integral differs from π by at most $T^{-1}\int_{\mathbb R}(1+u^2)^{-3/2}du=2/T$. At fixed W and finite time the bulk trace limit follows by finite-range Lieb–Robinson approximation to a fixed local interval, then convergence of balanced local marginals to unbiased independent spins (hypergeometric sampling). Bounded convergence applies to disorder and the time integral. No exchange of W→∞ and T→∞ at fixed W is justified. In particular an arbitrarily narrow central spectral peak can mimic a conserved component throughout this window.

### Exact triangular integral

For fixed $a>0$, symmetry and the length of the intersection of two shifted field intervals give

$$
\begin{aligned}
I_a(W)&=\int_{-W}^W\!\int_{-W}^W\frac{a\,dh_1\,dh_2}{4W^2(a^2+(h_1-h_2)^2)}
=2\int_0^{2W}\frac{2W-x}{4W^2}\frac{a}{a^2+x^2}\,dx\\
&=\frac{\arctan(2W/a)}W-\frac{a}{4W^2}\log(1+4W^2/a^2)\\
&=\frac{\pi}{2W}-\frac{a\log W}{2W^2}+O_a(W^{-2}).
\end{aligned}
$$

The unshifted antiparallel loss uses $a=1$. The alternative kernel $a=1/2$ gives $\arctan(4W)/W-\log(1+16W^2)/(8W^2)$. In neither case is the error after the leading term alone $O(W^{-2})$. The logarithm is harmless for (2). The dimer coefficient and canonical factor have precedents detailed in [Related work](README.md#related-work); the proof above concerns their dynamical validity.
