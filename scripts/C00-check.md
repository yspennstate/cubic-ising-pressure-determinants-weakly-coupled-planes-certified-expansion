# Exact rational check at x=exp(−2K)=9/14

Here t=tanh K=5/23, K=(log(14/9))/2, and the normalization is log Z per site, each bond counted once. The test value is independent of any assumed value of the critical coupling.

| Method | Lower pressure bound | Upper pressure bound |
|---|---:|---:|
| Undamped Chebyshev, m=8 | 0.706067139508 | 0.831067139509 |
| Undamped Chebyshev, m=11 | 0.723255122721 | 0.814164213631 |
| Signed polynomial residuals, ten moments, 4,096 intervals | 0.748554735713 | 0.813923634473 |
| Restricted cycles and periodic tube, independent checks | **0.775769077586** | **0.782963191171** |

The last row uses separate bounds, independent of Lee–Yang moments. No point estimate or criticality is asserted. All displayed intervals use outward rational rounding. The scripts require only Python 3 with the standard library and a C++ compiler.

## Reproduction from the directory containing this file

```sh
python C00-box.py 10 > moments.txt
diff C00-moments.txt moments.txt
python C00-animals.py 7 > animals.txt
head -8 moments.txt > first7.txt
diff first7.txt animals.txt
python C00-cert.py < moments.txt
g++ -O3 C00-loops.cpp -o cycle_counts
./cycle_counts
python C00-lower.py
python C00-transfer.py
```

### Local cosine moment arithmetic

Use c₀=1 and c_j as in C00-proof. For a cuboid of dimensions a,b,c and all exterior spins fixed plus, define
$$
 P_{a,b,c}(u)=\sum_{S\subseteq[a]\times[b]\times[c]} u^{|S|}x^{6|S|−2e(S)}
$$
where e(S) counts internal nearest-neighbor edges of S. In its logarithm any monomial with connected support and coordinate spans (including endpoints) d₁,d₂,d₃ occurs with translation count ∏(a_i−d_i+1)₊. Taking the second backward difference in each dimension therefore selects exactly its minimal cuboid. The sum of spans is at most j+2 for degree j by a spanning tree argument. Summing the differences of −j[u^j]log P over all cuboids of span sum ≤j+2 gives c_j. Cuboids with a nonpositive side have zero logarithm. Larger cutoffs do not change earlier coefficients. The program rescales u by 14⁶ to use only integers. Each occupied site with b previously occupied neighbors contributes 9^{6−2b}14^{2b}. The logarithmic derivative is computed by series division.

The independent animal program enumerates connected translation classes, obtaining 1,3,15,86,534,3481,23502 for sizes 1 through 7. On each support S inclusion-exclusion over subsets T of S isolates monomials of log P with exactly that support. This program expands the logarithm directly. It matches the first seven nonconstant coefficients exactly, including every coefficient needed for m=8. The cuboid program alone was run through order ten.

### Undamped Chebyshev check

In C00-proof replace F by 1+T_m. Its ratio is nonnegative and at most sech²(mh), hence 0≤Q−p≤1/m. By the Chebyshev recurrence, equivalently C04, setting u=exp(−2h) gives
$$
 Q−3K=\int_0^1 \frac{u^{m−1}+u^{2m−1}−\sum_{j=1}^{m−1} c_j(u^{j−1}−u^{2m−j−1})}{(1+u^m)^2}\,du .
$$
Expand the reciprocal denominator as ¼Σ_{j≥0}(j+1)((1−u^m)/2)^j. The omitted tail starting at j=64 is at most 66/2^65. Integrals of u^{a−1}(1−u^m)^j start at 1/a and each step multiplies by m(j+1)/(a+m(j+1)). This proves Q∈[0.831067139508,0.831067139509] for m=8 and Q∈[0.814164213630,0.814164213631] for m=11. Logarithms use log y=2Σ_{k≥0}v^{2k+1}/(2k+1), v=(y−1)/(y+1), for y≥1 after inversion if necessary. The tail is bounded by the first omitted term divided by 1−v².

### Signed polynomial residuals

Write q=(1+cos θ)/2, T=cosh²h, so K_h=tanh(h)T/(T−q). Compute A_j=∫q^j dν by the binomial expansion of cos^{2j}(θ/2). In each case f=q or f=1−q, solve the rational system for the monic polynomial g of degree n=5 orthogonal to 1,q,…,q^{n−1} under f dν. This choice increases accuracy. Validity only needs the sign of F=f g² and nonzero denominators at the sampled nodes. These were checked by exact arithmetic. Approximate M by integrating K_h(1−F(q)/F(T)). The factor after division has degree 2n, so the expectation uses only A₀,…,A_{2n}. This gives a lower bound for f=q and an upper bound for f=1−q.

For u=i/J, J=4096, clamp the lower and upper values to [0,1]. Magnetization is nonincreasing in u by convexity in field. Thus the upper values may be replaced by running minima. Use the left upper and right lower values on each interval to bound the pressure integral against du/(2u), putting the right lower value at u=1 equal to zero. On [0,1/J] the contribution lies between zero and 1/J since M≥tanh h. Directed rounding is explicit in the code.

### Independent lower bound

The high-temperature even-subgraph expansion contains every union of pairwise vertex-disjoint simple cycles of length ≤16 with no multiplicity, since the components then identify the cycles. On sufficiently large cubic tori the per-site counts for lengths ℓ=4,6,…,16 are
$$a_ℓ=3,22,207,2412,31754,452640,6840774.$$
C00-loops enumerates rooted simple walks starting in a prescribed direction. Every endpoint neighboring the origin gives a closing step. Multiply by six and divide by 2ℓ for orientations and possible roots. The pruning uses the necessary Manhattan distance remaining.

Let the cycle weights be λ t^ℓ, and let B₀=Σℓ a_ℓ t^ℓ be the total unscaled weight through any vertex. For a fixed cycle γ of length ℓ, all cycles intersecting it have total unscaled weight at most B₀(2ℓ+1)/3. Charge each intersecting cycle to the first vertex of γ it visits, in a fixed linear ordering following γ. Except at the first vertex it cannot use the previous edge. That edge has weight B₀/3 by symmetry, since each cycle through the vertex uses two of six edges. The probability that γ is vacant in the weighted packing model is therefore at least exp(−λ B₀(2ℓ+1)/3). Indeed delete all intersecting cycles from a packing. Summing over all possible preimages multiplies the remaining weight by at most the product of 1+λ t^{|δ|} over intersecting δ, including γ.

The derivative of the log packing partition function with respect to λ is the sum of t^{|γ|} times these vacancy probabilities by marked insertion. Integrating from 0 to 1 yields
$$
 p≥\log2+3\log\cosh K+\sum_ℓ a_ℓ t^ℓ\varphi(B₀(2ℓ+1)/3),
 \qquad \varphi(s)=\int_0^1 e^{-λs}dλ .
$$
The Taylor polynomial Σ_{k=0}^{15}(−s)^k/(k+1)! lies below φ(s) for s≥0 by the signed remainder. This gives the reported lower endpoint.

### Independent upper bound

Take even torus lengths. In any direction a symmetric transfer matrix A gives Z=tr(A^L). The ℓ^L norm of its absolute eigenvalues decreases as the even length L increases. Thus shortening first one and then another period to four only increases the pressure. Sending the third period to infinity gives p≤log ρ(T)/16 for the 4×4 transverse transfer matrix. This statement uses the symmetric matrix or the similar matrix placing all within-layer weights on the entering layer.

Write T=exp(48K)W/14^{48}. For layer spins s and t, W_{s,t}=14^{48−d}9^d with d the sum of the 32 within-layer disagreements of s and the 16 disagreements between s and t. The program applies the cross-layer product by a tensor of sixteen 2×2 matrices and then the diagonal factor. For any positive integer vector v, Wv≤R v coordinatewise gives ρ(W)≤R. Starting with all ones, each subsequent v is a shifted and rounded positive version of the previous output. Only the final exact inequality matters. Iteration 24 gives
$$
 R=70709632186170354095603272334579783950172097820862859806.
$$
This implies p≤3K+log(R/14^{48})/16≤0.782963191171.

The transfer script includes a weaker independent elementary lower estimate. In an open cubic box choose all horizontal faces and all faces parallel to the first and third axes. Their boundaries are linearly independent over the two-element field. Edges parallel to the second axis force vanishing of the horizontal coefficients by induction in the first axis, and the same reasoning with the third axis handles the rest. The asymptotic number of faces per vertex is two. Since cancellations can only reduce edge count, they contribute a lower factor (1+t⁴)^2 per site in the limit.
