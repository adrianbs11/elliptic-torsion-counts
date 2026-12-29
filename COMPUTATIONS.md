# Computations and reproducibility

Section, equation and table numbers refer to the first arXiv version of the paper (December 2026).

The checks in these notes involve only the equations in the paper. The code is included to make the arithmetic in the tables reproducible. The analytic estimates do not rely on numerical approximations.

## Algebraic checks

The script `verify_models.py` expands the discriminants and the invariant identity. For the ten binary rows it factors $F$ over $\mathbb{Q}$, constructs the squarefree part and computes the two affine resultant tests of Section 4.1. It verifies the group law recurrence of Section 3.3 over the rational function field and splits the two-division cubic in the last three rows. The file `verify_sieve.py` checks the exponent comparisons in Section 8 by rational arithmetic and tests the divisor identity behind the weight (8.1) on a finite range. To reproduce the $2$-adic tests one uses the following finite loops.

1. For $C_2$ loop over $a,b\bmod64$ excluding $4\mid a,16\mid b$ simultaneously. Reject a nonintegral scaled $y$, then apply (4.2). This leaves $72$ pairs.
1. For $C_4$ take $A,b\bmod64$, $4\nmid b$, and use the expressions in Section 4.3. Among the 2048 pairs with $Ab$ even, 128 satisfy (4.2). The successful classes are $8\mid A$, $b\equiv3\bmod4$.
1. For $C_6$ set $b=1$ and take odd $a\bmod2048$. The two congruences require $c_4$ modulo $2^{10}$ and $c_6$ modulo $2^{11}$ before division. Of the $1024$ odd residues, $256$ satisfy (4.2), namely $a\equiv7\bmod8$.

The separate script `Three_torsion_check.py` computes the signed counts by exact integer arithmetic, including every larger group containing three-torsion.

## Real integrals

For $C_2,C_3,C_4,C_6$ we use the regularized direction integrals following (6.3). The script `check_constants.py` splits the integral at the real roots, subtracts the harmonic term beyond $|t|=16$ and evaluates the remainder after inverting $t$. For $c_\Delta$ the integral in (10.1) is $\tfrac13\mathrm B(1/6,1/2)$ by the substitution $u=t^{-3}$.

For every finite area we use four compact charts. Write $H=F$ for the discriminant area and $H=P$ for the conductor area, with weighted degree $h$ for weights $(1,k)$. Set $w=1+k$, $\beta=w/h$ and

$$
 J(x,y)=\mathbf{1}_{\{\sigma F(x,y)>0\}}|H(x,y)|^{-\beta}.
$$

The sign is always that of $F$, even when $H=P$. On $|a|^k\ge |b|$ put $(a,b)=(\varepsilon R,tR^k)$ and on the complementary region put $(a,b)=(tR,\varepsilon R^k)$, where $\varepsilon=\pm1$ and $R>0$. The Jacobians are $R^k$ and $kR^k$. Integrating first in $R$ up to the boundary $|H|=1$ gives

$$
 V_H^\sigma=\frac1w\sum_{\varepsilon=\pm1}\int_{-1}^1
       \big(J(\varepsilon,t)+kJ(t,\varepsilon)\big)\,d t .
$$

For $c_N$ take $k=3/2$, $H=16F_0$ and sum both signs, thereby including $16^{-5/6}$ in the real area. The script `areas.py` splits each interval at the real roots. From each endpoint $z$ to the midpoint $m$ of the resulting interval we use $t=z+(m-z)u^{12}$, $0\le u\le1$, to reduce the endpoint singularities before Gauss--Legendre quadrature.

For example, the two conductor entries for $C_3$ have a simple exact relation. Changing $(a,b)$ to $(-a,-b)$ preserves both $F_3$ and $P_3$. We may therefore double the contribution of $b>0$, where $a=3b^{1/3}t$ gives $P_3=27b^2(t^3-1)$. Integrating in $b$ gives

$$
 V_{P_3}^{\sigma}=\frac12\int_{\sigma(t^3-1)>0}|t^3-1|^{-2/3}\,d t.
$$

The three intervals $(-\infty,0)$, $(0,1)$ and $(1,\infty)$ each contribute $\tfrac13\mathrm B(1/3,1/3)$ to the integral, by the substitutions $u=(-t)^3/(1+(-t)^3)$, $u=t^3$ and $u=t^{-3}$, respectively. The local factors are independent of the sign. Consequently $C_{C_3}^-=2C_{C_3}^+$, so under (HM) exactly two thirds of the curves with torsion $C_3$ have negative discriminant in the limit by conductor.

## Local integration at 2, 3, 5 and 7

The script `local.py` uses the primitivity weights $(i,j)$, including $(4,6)$ for the short equation. First take $v_p(a)<i$, then $v_p(a)\ge i$ and $v_p(b)<j$. In the first case, for each $v_p(a)=v$ we need only one representative of each class of the unit part of $a$ modulo $i$th powers. Indeed the change $(a,b)\mapsto(\lambda^i a,\lambda^j b)$ for $\lambda\in\mathbb{Z}_p^\times$ preserves the local data and Haar measure. The classes share the mass $(1-p^{-1})p^{-v}$ equally. The second case uses $j$th powers for $b$ and restricts $a$ to $p^i\mathbb{Z}_p$. We integrate in the remaining variable without renormalizing its measure.

Write $H(t)$ for $P$ in that variable, or for $16F_0$ in the short equation. On a ball $r+p^l\mathbb{Z}_p$ put $s=v_p(H'(r))$. If $v_p(H(r))<\min(l+s,2l)$, the valuation is constant. If $s<l$ and $v_p(H(r))\ge l+s$, then

$$
 p^{-l-s}H(r+p^lt)=c+ut+p^{l-s}Q(t),\qquad u\in\mathbb{Z}_p^\times,\quad Q\in\mathbb{Z}_p[t].
$$

This polynomial permutes the residue classes at every depth by simple lifting. Hence, for constant conductor exponent $f_p$, the mean of $p^{\alpha(v_p(H)-f_p)}$ on this ball is

$$
 p^{\alpha(l+s-f_p)}\frac{1-p^{-1}}{1-p^{\alpha-1}} .
$$

We subdivide balls that pass neither test. PARI's `elllocalred` gives $f_p$ and the scale of the minimal change of variables, whose valuation $u_p$ gives the discriminant weight $p^{12u_p/d}$. For the geometric sum we sample the two local data at excess valuations $0,1,2,4,8$ and subdivide if they differ. This sampling is a numerical test of constancy. It is the reason that agreement after refinement alone does not certify the digits.

## The product over larger primes

For discriminants the product over $p>7$ of $1-p^{-i-j}$ follows from $\zeta(i+j)$. For conductors direct truncation can converge slowly. We describe the acceleration in `products.py`. For $p>7$ the local factor is rational in $p^{-1}$ and $p^\alpha$ once the number of simple branches modulo $p$ is known. For the weighted families we add the contribution from $p\mid a,b$ using the valuations in the proof of Lemma 7.1.

For clarity we give the factor for the short equation in (10.1). Put $x=p^{-1}$, $y=p^{5/6}$, $z=(1-x)/(1-xy)$ and $U=(1-x)(x^2+x^3y+x^4y^2)$. The factor is

$$
 1-x^2+x(1-x)(z-1)+U
 +x^5y^4\big(1-x^2+x(1-x)(yz-1)+y^2U\big).
$$

Indeed there are $p-1$ solutions of $F_0\equiv0\bmod p$ away from the origin, parametrized by $(-3t^2,2t^3)$ for $t\ne0$. This accounts for the term with $z-1$ on the set with a unit coordinate. When both coordinates are divisible by $p$ but $(A,B)\notin p^2\mathbb{Z}_p\times p^3\mathbb{Z}_p$, the valuations of $F_0$ are $2,3,4$ according as $v_p(B)=1$, or $v_p(A)=1$ and $v_p(B)\ge2$, or $v_p(A)\ge2$ and $v_p(B)=2$. These give $U$ since $f_p=2$. In the remaining case write $(A,B)=(p^2A',p^3B')$. Primitivity excludes a second division. The measure acquires $x^5$, $v_p(F_0)$ increases by six and $f_p=2$ throughout this branch. The expression in parentheses is thus the moment of $y^{v_p(F_0(A',B'))}$ on the allowed primed pairs.

The branch count depends only on $r=p\bmod q$ for some $q\in\{1,5,7,8,9,12\}$. For quadratic factors this follows by quadratic reciprocity. For the cubic factors in the $C_7$ and $C_9$ rows, set $t=\zeta_q+\zeta_q^{-1}$ with $\zeta_q$ a primitive $q$th root of unity and $q=7,9$, respectively. Substitution gives roots $-2t^2+t+2$ and $-t^2-2t+1$ in the chart $b=1$. Each generates the real cubic field, so the factor has three roots for $p\equiv\pm1\bmod q$ and none otherwise.

Let $e$ be the denominator of $\alpha$ in lowest terms. Write the local factor as $R_r(T)$ with $T=p^{-1/e}$. For primes above a cutoff $Y$ expand $\log R_r(T)=\sum_{n>e}b_n(r)T^n$. To account for the prime powers in a logarithmic Euler product define, successively,

$$
 g_n(r)=b_n(r)-\sum_{\substack{k\mid n\\k>1}}\frac{g_{n/k}(r^k)}{k},
 \qquad g_n(r)=\sum_{\chi\bmod q}\widehat g_n(\chi)\chi(r),
$$

taking $b_n=0$ for $n\le e$. Indeed the term of degree $nk$ from a character at degree $n$ involves $\chi(p)^k/k=\chi(p^k)/k$. Thus the expression

$$
 \sum_{e<n\le eK}\sum_{\chi\bmod q}\widehat g_n(\chi)
                \log L_{>Y}(n/e,\chi)
$$

matches the logarithm of the tail through degree $eK$ at each prime. Here $L_{>Y}$ omits the Euler factors through $Y$. We evaluate the $L$-values by Hurwitz zeta functions and multiply the original factors directly for $7<p\le Y$.

## Reproducing Table 4

Run `python compute.py`, then `python compute.py --fine`, followed by `python table.py`. The two runs use $80$ and $160$ quadrature nodes per half interval, respectively, and $40$ and $48$ decimal digits for the regularized integrals. The initial residue depths at $2,3,5,7$ increase from $(11,6,4,4)$ to $(12,7,5,5)$ with a change of sample representatives. We use $(Y,K)=(101,8)$ and $(257,10)$. The largest absolute change in a coefficient was below $2.5\cdot10^{-10}$. The script `products.py` compares the explicit factors with direct local integration at the primes from $11$ to $37$ for the fourteen marked families, and at $11$ for the short equation. We also checked the branch counts by enumeration for $7<p\le257$ and the products over $p>7$ with $(Y,K)=(401,11)$.

The script `check_roots.py` performs these last two checks. The code and CSV files include the local factors, real areas and numerical results.


## The height comparison in Proposition 9.1

Run `python check_height_constant.py` with the standard library to check the normalization for full rational two-torsion. The script verifies that modulo 27 the integrality test admits 243 pairs and that division by the fourth and sixth powers of 3 excludes three of these. The conditional proportion excluded is 1/81.

At height X = 4R⁶, write the three roots as r, s, −r−s. The inequality r²+rs+s² ≤ R² becomes (2s+r)² ≤ 4R²−3r². For each integer r the script counts the s in this interval with integer square roots, removes the three repeated-root lines, and uses Möbius inversion to exclude common square divisors of r and s. Division by six removes the orderings. This particular check includes all curves with full rational two-torsion, including larger groups. The latter have lower order in height.

| R | Classes | Classes / X^(1/3) |
|---:|---:|---:|
| 10000 | 55857753 | 0.351881794 |
| 100000 | 5586094496 | 0.351901902 |
| 1000000 | 558612611696 | 0.351903894 |

Only the integer counts are exact. Section 9.3 (Remark 9.2) explains the limiting coefficient and the comparison with Cullinan, Kenney and Voight.

## Exact counts by discriminant and by height

The script `convergence.py` produces the exact counts of Table 2 (the numerical illustration in Section 1.4), of the table in Remark 9.2 and of Table 5 (Section 10.3). All of them count curves whose torsion subgroup *contains* the given group; curves with strictly larger torsion are of lower order.

* For $C_3$ the count is the number of primitive pairs $(a,b)$ with $b>0$ and $0<\sigma b^3(a^3-27b)\le X$, computed line by line in $b$ with integer cube roots and M\"obius inversion (`Three_torsion_check.py`). The model is minimal at every prime, and $(a,b)$, $(-a,-b)$ give the same curve.
* For $C_2\times C_2$ the pairs $(a,b)$ with $\gcd(a,b)$ squarefree are enumerated with $|ab(a-b)|\le (X/16)^{1/2}$, or $\le(256X)^{1/2}$ on the three sets where the scale at $2$ is two (Section 4.3). The result is divided by six.
* For $C_5$ the coprime pairs with $0<\sigma F_5(a,b)\le X$ are enumerated and the result is divided by four.

The conductor counts of Table 6 are not computed here. They were read from the LMFDB, which contains every elliptic curve over $\mathbb{Q}$ of conductor at most $500000$, by searching for the torsion structure and the conductor range.
