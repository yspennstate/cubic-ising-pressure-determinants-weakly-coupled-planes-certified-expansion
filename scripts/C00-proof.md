# A dyadic pressure expansion with computable error and a magnetic criterion

Private research, 14 December 2026. Derived from the Lee–Yang circle theorem. The answer below is a convergent series with growing moment cost. It leaves a finite Onsager-style expression and evaluation of the cubic critical coupling open. No novelty claim is made.

## 1. Input and conventions

Write p(h) for pressure per site, each positive coordinate bond counted once, interaction K≥0 and uniform field h in the exponential. Write p=p(0) and M(h)=p'(h), h>0. Let ν be the even probability measure of limiting Lee–Yang root angles, using fugacity exp(−2h). For the isotropic cubic case the aligned-spin energy constant is B=3K. In the direction-dependent case use B=K₁+K₂+K₃. We use the standard Lee–Yang theorem and thermodynamic limit as in [Friedli and Velenik, chapter 3](https://doi.org/10.1017/9781316882603.004).

For clarity, a periodic torus with V sites has normalized polynomial
P(u)=Σ_{S⊂Λ} u^{|S|} exp(−2 Σ_{e∈∂S} K_e)
after dividing Z by exp(V(B+h)). The roots are on the unit circle. Put z=cos θ and Y=cosh(2h). The cosine moments c_j=∫cos(jθ)dν are the stabilized coefficients −(j/V)[u^j]log P(u). Indeed introduce a separate variable at each site. A monomial of the logarithm with disconnected support has coefficient zero because setting other variables to zero factors the partition polynomial over the support components. For degree j all connected supports fit in radius j−1 from an anchor site, and multiplicities, edge weights and translation counts per site stabilize, e.g. for torus side >2j+2. These moments determine and hence give weak convergence of the symmetric root measures on the circle.

Differentiating the logarithm after passing to the limit for h>0 gives
$$
 M(h)=\int K_h(θ)dν,\qquad K_h(θ)=\frac{\sinh(2h)}{Y-z},\qquad
 p=B+\int_0^\infty (1-M(h))\,dh .
$$
Indeed the logarithmic expansion converges locally uniformly there, p(h)−h→B at infinity, and pressure is 1-Lipschitz at h=0 by the spin bound. Thus 0≤M≤1. By convexity the right limit L=M(0+) exists.

## 2. Nested approximants

Fix an integer r≥1. For N=1,2,4,…, let T_N be the Chebyshev polynomial of the first kind, and define
$$
 G_N(x)=\frac{1-T_N(x)}{N^2(1-x)},\qquad
 F_N(x)=\big((1+x)/2\big)^N G_N(x)^r,\qquad
 R_N=F_N(z)/F_N(Y).
$$
The removable value is G_N(1)=1. Since
$$
 G_N(z)=\left(\frac{\sin(Nθ/2)}{N\sin(θ/2)}\right)^2,
 \qquad G_N(Y)=\left(\frac{\sinh(Nh)}{N\sinh h}\right)^2,
$$
we have 0≤R_N≤1. Set
$$
 M_N(h)=\int K_h(θ)(1-R_N)\,dν,\qquad
 Q_N=B+\int_0^\infty (1-M_N(h))\,dh .
$$
The numerator F_N(Y)−F_N(z) cancels Y−z, so M_N uses only moments of order <N+r(N−1). This is a prescription in finite polynomial arithmetic and one scalar integral at each scale. The latter reduces to integration of a rational function with u=exp(−2h). Near u=0, M_N=1+O(u) from the polynomial ratio or the bounds below, and the finite divided difference is regular at u=1. In particular Q₁=B+log 2.

The identity G_{2N}(x)=G_N(x)(1+T_N(x))/2 gives R_{2N}=R_N D_N, where
$$
 D_N=\left(\frac{1+z}{1+Y}\right)^N
      \left(\frac{1+T_N(z)}{1+T_N(Y)}\right)^r\in[0,1] .
$$
Consequently Δ_N=Q_N−Q_{2N}≥0. For N≥2 the last doubling in G_N shows R_N≤sech²(Nh/2). For N=1 this follows from the damping factor ((1+z)/(1+Y)). Thus
$$
 0≤Q_N-p=\int_0^\infty\int K_h R_N\,dν\,dh≤2/N,
 \qquad
 p=B+\log 2-\sum_{N=1,2,4,\ldots} Δ_N .
$$
There is a computable sharpening for N≥2. With A_N=∫((1+z)/2)^N dν and b=min(1,NA_N/2), the error is at most (2/N)b(1−log b), with value zero at b=0. Indeed the integrand is at most sech²(Nh/2) min(1,A_N coth h) since K_h≤coth h. Use coth h≤(N/2)coth(Nh/2) and integrate by t=tanh(Nh/2). A root gap |θ|≥δ>0 gives A_N≤cos^{2N}(δ/2) and exponential convergence, without needing the gap to compute this bound.

## 3. What the increments detect

With representatives −π≤θ≤π, define
$$
 w_N(θ)=\int_0^\infty K_h(θ)R_N(1-D_N)\,dh .
$$
Then Δ_N=∫w_N dν by positivity. There are constants depending only on r such that
$$
 c_r\mathbf{1}_{|Nθ|≤1} ≤ w_N(θ) ≤ C_r(1+|Nθ|^{2r+2})^{-1}. \tag{1}
$$
To prove this put s=Nh, y=Nθ. For h≤1, the bounds 1−cos θ ≥ 2θ²/π², cosh(2h)−1≥2h² and sinh(2h)≤C h yield K_h/N≤C s/(s²+y²). For h≥1, use K_h≤coth 1 and |y|≤πs. Together these give K_h/N≤C s(1+s)/(s²+y²). Also
$$
 R_N≤C_r\min(1,|y|^{-2r})\operatorname{sech}^2(s/2),\qquad
 1-D_N≤C_r\min(1,s²+y²).
$$
For the first, retain the numerator G_N(z)^r≤min(1,(π/|y|)^{2r}) and the final doubling in its denominator, using damping alone for N=1. For the second, use 1−a^j≤j(1−a) on [0,1] and 1−cos²(v)/cosh²(u)≤u²+v². Integrating the product against ds proves the upper estimate. On 1/2≤s≤1, |y|≤1, K_h/N is bounded below by a positive constant, as are G_N(z)≥4/π² and 1/G_N(Y)≥1/sinh²(1). The damping is at least (1−1/(4N))exp(−1/N), by Bernoulli's inequality and log cosh h≤h²/2. Finally 1−D_N≥tanh²(1/2). This proves (1).

Write U(t)=ν(|θ|≤t). For each 0<a<2r+2, (1) implies
$$
 \sum_{N\text{ dyadic}} N^a Δ_N<∞
 \iff \int |θ|^{-a}dν<∞,
 \qquad
 Δ_N=O(N^{-a})\iff U(t)=O(t^a)\quad(t↓0). \tag{2}
$$
For the sum, split dyadic scales at N=1/|θ| and bound the two geometric sums. The lower bound applies for |θ|≤1, which is sufficient for finiteness. For the pointwise estimate, use (1) on |θ|≤1/N and then on 2^j/N<|θ|≤2^{j+1}/N. The upper series in j converges because a<2r+2. Monotonicity of U extends its bounds from dyadic points.

For 1≤a<2 the pointwise criterion is also equivalent to M(h)=O(h^{a-1}), since for 0<h≤1 the kernel K_h is comparable to h/(h²+θ²), and the same annular argument applies. At a=2 the sum criterion gives
$$
 \sum_{N\text{ dyadic}} N^2 Δ_N<∞
 \iff \lim_{h↓0} M(h)/h <∞ .
$$
Indeed M(h)/sinh(2h)↑∫(1−cos θ)^{-1} dν. This is the zero-field linear response when L=0, and diverges whenever L>0. The boundedness of N²Δ_N alone does not imply the required summability. These criteria do not evaluate a magnetic exponent.

## 4. Exact leading constant for r=1

For r=1,
$$
 \lim_{N→∞} N(Q_N-p)=L,
 \qquad \lim_{N→∞}2NΔ_N=L . \tag{3}
$$
In particular 2Q_{2N}−Q_N converges with error o(1/N) for each fixed set of couplings. This extrapolated estimate need not be one-sided.

Here are details to avoid an assumption of a continuous root density. The bound M(h)≤1 implies U(t)≤Ct as above. Split a possible atom at θ=π evenly between ±π, and let λ_N be N times the pushforward of ν by θ↦Nθ. Thus λ_N([−R,R])≤CR. Every subsequence has a further vaguely convergent subsequence by local boundedness. For s>0 fixed, the kernels K_{s/N}(y/N)/N tend locally uniformly to 4s/(4s²+y²), and their tails against λ_N are O_s(1/R) beyond radius R≥1 by dyadic summation. It follows that any limit λ satisfies
$$
 \int_{\mathbb R}\frac{4s}{4s²+y²}dλ(y)=L \quad(s>0).
$$
The solution λ=L dy/(2π) is unique among even measures with this growth. Indeed set x=1/(1+y²), push x dλ to [0,1], and use the preceding identity to fix all integrals of 1/(1+tx) for t=4s²−1>−1. Expansion near t=0 fixes all polynomial moments, determining this finite measure and hence the even λ.

For r=1, with θ=y/N, h=s/N, the damping tends to one and R_N tends locally uniformly to
$$
 \left(\frac{\sin(y/2)}{y/2}\right)^2 \left(\frac{s}{\sinh s}\right)^2.
$$
The preceding tail bound suffices for each s. For integration over s the scaled error integrand is dominated by sech²(s/2). Dominated convergence shows the limit of N(Q_N−p) is L times
$$
 \int_0^\infty\left(\frac{s}{\sinh s}\right)^2
 \int_{\mathbb R}\left(\frac{\sin(y/2)}{y/2}\right)^2
 \frac{4s}{4s²+y²}\frac{dy}{2π}\,ds.
$$
The inner integral equals 2∫₀¹(1−t)exp(−2st)dt by writing the squared sinc as the Fourier transform of (1−|t|) on [−1,1] and integrating the Cauchy kernel. The outer integral becomes
$$
 \int_0^\infty \frac{2s−1+e^{-2s}}{2\sinh^2 s}\,ds
 =[s−s\coth s]_0^\infty=1 .
$$
This proves (3) by subtraction.
