# Exact Steinhaus Threshold and New Sharp Subregion of Region CII

**Primary source.** N. Caro-Montoya, D. Núñez-Alarcón, and D. Serrano-Rodríguez, *The sharp constants in the real anisotropic Littlewood's $`4/3`$ inequality and applications*, *Proceedings of the American Mathematical Society* **153** (2025), 5053–5067, `DOI: 10.1090/proc/17367`, `arXiv:2407.06804v3`. We resolve the exact threshold for the Steinhaus Khintchine constants $`\mathsf{S}_r`$ (the source TeX defines the macro `\St` to render as $`\mathsf{S}_r`$) and a new exact subregion of **Section 1, Problem 2**, using **Proposition 2.4**, **Theorem 2.7**, and **Theorem 3.1**.

## Main theorem

Define

```math
\rho := \frac{\ln 2}{\ln(4/\pi)} = 2.86940859074496655067\ldots,
\qquad \frac{1}{\rho} = 0.34850387052768120196\ldots,
\qquad 1+\frac{1}{\rho} = 1.34850387052768120196\ldots.
```

For $`r \in [2,\infty]`$, let $`\mathsf{S}_r`$ be the Steinhaus Khintchine constant

```math
\mathsf{S}_r := \sup_{N\ge 1,\ a\in\mathbb{C}^N\setminus\{0\}}
\frac{\left(\sum_{j=1}^N \lvert a_j\rvert^r\right)^{1/r}}
{\mathbb{E}\left\lvert\sum_{j=1}^N a_j\varepsilon_j\right\rvert},
```

where $`\varepsilon_1,\dots,\varepsilon_N`$ are independent uniform random variables on the unit circle $`\mathbb{T}`$. Then:

1. **Exact threshold.** For every $`r\in[2,\infty]`$,

   ```math
   \mathsf{S}_r = 1
   \quad\Longleftrightarrow\quad
   r \ge \rho.
   ```

   Equivalently, for every $`N\ge 1`$ and all $`a_1,\dots,a_N\in\mathbb{C}`$,

   ```math
   \left(\sum_{j=1}^N \lvert a_j\rvert^r\right)^{1/r}
   \le \mathbb{E}\left\lvert\sum_{j=1}^N a_j\varepsilon_j\right\rvert
   \qquad\text{holds for all }a
   \quad\Longleftrightarrow\quad
   r\ge\rho.
   ```

   For $`2\le r<\rho`$, the vector $`(1,1)`$ gives the explicit lower bound
   $`\mathsf{S}_r\ge \frac{\pi}{4}\,2^{1/r}>1`$.

2. **New exact subregion of Region CII.** Let $`\mathsf{L}^{\mathbb C}_{a,b}`$ be the complex anisotropic Littlewood constant of the source. Then

   ```math
   \mathsf{L}^{\mathbb C}_{a,b}=1
   \qquad\text{whenever}\qquad
   \frac{1}{a}+\frac{1}{b}\le 1+\frac{1}{\rho},
   \qquad a,b\in[1,\infty].
   ```

   This strictly contains Region $`\mathsf{CI}=\{1/a+1/b\le 1\}`$ and reaches the new boundary points $`(a,b)=(1,\rho)`$ and $`(\rho,1)`$, where $`\mathsf{L}^{\mathbb C}_{1,\rho}=\mathsf{L}^{\mathbb C}_{\rho,1}=\mathsf{S}_\rho=1`$.

**Scope note.** The complementary strip $`1+\frac{1}{\rho}<\frac{1}{a}+\frac{1}{b}\le \frac{3}{2}`$ (apart from the classical Blei points $`(1,2)`$ and $`(2,1)`$) and the exact values of $`\mathsf{S}_r`$ for $`2\le r<\rho`$ remain open. The theorem determines the exact threshold for $`\mathsf{S}_r=1`$ and resolves Problem 2 on the entire new subregion displayed above.

---

## Proof

### Step 1: Reduction to a two-variable inequality

For $`r\ge 2`$ put

```math
K(x) := \mathbb{E}\lvert 1+x\varepsilon_1\rvert
= \frac{1}{2\pi}\int_0^{2\pi}\sqrt{1+x^2+2x\cos\theta}\,d\theta,
\qquad x\in[0,1].
```

We prove the two-variable inequality

```math
K(x)\ge (1+x^\rho)^{1/\rho}
\qquad\text{for all }x\in[0,1]. \tag{2}
```

**Conditioning induction at the critical exponent $`\rho`$.** We prove, by induction on $`N`$, that for every $`a_1,\dots,a_N\in\mathbb{C}`$,

```math
\mathbb{E}\left\lvert\sum_{j=1}^N a_j\varepsilon_j\right\rvert
\ge \left(\sum_{j=1}^N \lvert a_j\rvert^\rho\right)^{1/\rho}.
```

This is stated strictly at the critical exponent $`\rho`$, not for general $`r\ge 2`$ — the passage from $`\rho`$ to all $`r\ge\rho`$ is done separately in Step 3 using $`\ell_r`$-monotonicity. Absorb the phases of the $`a_j`$ into the uniform variables $`\varepsilon_j`$, so we may assume $`a_j\ge 0`$. The case $`N=1`$ is $`\mathbb{E}\lvert a_1\varepsilon_1\rvert=a_1`$. For $`N\ge 2`$, if $`a_N=0`$ the claim follows from the induction hypothesis for $`N-1`$. Assume $`a_N>0`$, and put

```math
X:=\sum_{j=1}^{N-1}a_j\varepsilon_j,\qquad S:=\lvert X\rvert.
```

Because $`\varepsilon_N`$ is uniform on $`\mathbb{T}`$ and independent of $`X`$, and because $`X`$ is rotationally invariant, conditioning on $`X`$ gives, for every $`s\ge 0`$,

```math
\mathbb{E}\big[\lvert X+a_N\varepsilon_N\rvert \,\big|\, \lvert X\rvert=s\big]
= \mathbb{E}\lvert s+a_N\varepsilon_N\rvert =: F(s,a_N).
```

For $`s,a\ge0`$, the homogeneous symmetric kernel $`F(s,a)=\mathbb{E}\lvert s+a\varepsilon\rvert`$ satisfies, when $`a>0`$,

```math
F(s,a)=a\,\mathbb{E}\left\lvert\frac{s}{a}+\varepsilon\right\rvert
=a\,\mathbb{E}\left\lvert 1+\frac{s}{a}\varepsilon\right\rvert
=a\,K\!\left(\frac{s}{a}\right),
```

and $`F(s,a)=F(a,s)`$ by rotational invariance of $`\varepsilon`$ (multiplying inside the absolute value by $`\bar\varepsilon`$). In particular $`F(0,a)=a`$, $`F(s,0)=s`$, and $`F(s,a)=\max(s,a)\,K(\min(s,a)/\max(s,a))`$ with $`K(0)=1`$. We now check $`F(s,a_N)\ge(s^\rho+a_N^\rho)^{1/\rho}`$ in all cases. If $`a_N=0`$ or $`s=0`$ it is immediate. If $`0<s\le a_N`$, then $`s/a_N\in(0,1]`$ and inequality (2) gives

```math
F(s,a_N)=a_N K\!\left(\frac{s}{a_N}\right)
\ge a_N\left(1+\left(\frac{s}{a_N}\right)^\rho\right)^{1/\rho}
=(s^\rho+a_N^\rho)^{1/\rho}.
```

If $`s>a_N>0`$, use symmetry $`F(s,a_N)=F(a_N,s)=sK(a_N/s)`$ with $`a_N/s\in(0,1)`$ to obtain the same bound. Hence

```math
\mathbb{E}\lvert s+a_N\varepsilon_N\rvert \ge \big(s^\rho+a_N^\rho\big)^{1/\rho}
\qquad\text{for all }s,a_N\ge0.
```

Therefore, using the induction hypothesis $`\mathbb{E}S\ge(\sum_{j=1}^{N-1}a_j^\rho)^{1/\rho}`$ and Jensen's inequality for the convex function $`s\mapsto(s^\rho+a_N^\rho)^{1/\rho}`$ on $`[0,\infty)`$ (its second derivative is $`(\rho-1)a_N^\rho s^{\rho-2}(s^\rho+a_N^\rho)^{1/\rho-2}\ge0`$ for $`s>0`$, and it is continuous at $`0`$),

```math
\mathbb{E}\lvert X+a_N\varepsilon_N\rvert
=\mathbb{E}_S\Big[F(S,a_N)\Big]
\ge \mathbb{E}_S\left[\big(S^\rho+a_N^\rho\big)^{1/\rho}\right]
\ge \left(\big(\mathbb{E}S\big)^\rho+a_N^\rho\right)^{1/\rho}
\ge \left(\sum_{j=1}^N a_j^\rho\right)^{1/\rho}.
```

This completes the induction at $`r=\rho`$. $`\square`$ Step 1.

### Step 2: Proof of the two-variable inequality (2)

Put

```math
D(x):=(1+x^\rho)^{1/\rho},\qquad x\in[0,1].
```

We show $`K(x)\ge D(x)`$ on $`[0,1]`$, with equality at $`x=0`$ and $`x=1`$. The argument is split into $`(0,\frac12]`$, $`[\frac12,\frac{39}{40}]`$, and $`[\frac{39}{40},1)`$.

#### Step 2(A): Small $`x`$, $`x\in(0,\frac12]`$

By the Parseval identity (equivalently, the binomial expansion after expanding the square root),

```math
K(x)=\sum_{n=0}^{\infty}\binom{1/2}{n}^{\!2}x^{2n},
\qquad \lvert x\rvert<1.
```

Here $`\binom{1/2}{n}=\frac{(-1)^{n-1}(2n-3)!!}{2^n n!}\ne0`$ for every $`n\ge1`$ while $`\binom{1/2}{0}=1`$, so every coefficient $`\binom{1/2}{n}^2`$ is strictly positive. The first four terms are

```math
K(x)=1+\frac{1}{4}x^2+\frac{1}{64}x^4+\frac{1}{256}x^6+\cdots,
\qquad\text{hence}\qquad
K(x)\ge 1+\frac{1}{4}x^2+\frac{1}{64}x^4\ge 1+\frac{1}{4}x^2.
```

Next, $`\rho = \ln 2/\ln(4/\pi) > 14/5 = 2.8`$: indeed, using $`\pi>314159/100000`$,

```math
\rho>\frac{14}{5}
\iff 2^5>\left(\frac{4}{\pi}\right)^{14}
\iff 32\pi^{14}>4^{14},
```

which follows from the exact integer inequality

```math
32\cdot 314159^{14} > 4^{14}\cdot 100000^{14}.
```

Since $`x\in(0,1]`$ and $`\rho>14/5`$, we have $`x^\rho\le x^{14/5}`$, and the function $`p\mapsto(1+x^p)^{1/p}`$ is nonincreasing on $`(0,\infty)`$: its logarithmic derivative is

```math
\frac{d}{dp}\frac{\ln(1+x^p)}{p}
=\frac{p x^p\ln x/(1+x^p)-\ln(1+x^p)}{p^2}\le 0
```

because $`\ln x\le0`$ and $`\ln(1+x^p)\ge0`$. Hence

```math
D(x)=\left(1+x^\rho\right)^{1/\rho}
\le \left(1+x^{14/5}\right)^{5/14}.
```

By Bernoulli's inequality (concavity of $`t\mapsto t^{5/14}`$ at $`t=1`$), for $`u=x^{14/5}\ge0`$,

```math
\left(1+x^{14/5}\right)^{5/14}\le 1+\frac{5}{14}x^{14/5}.
```

Finally, for $`x\in(0,\frac12]`$,

```math
\frac{5}{14}x^{14/5}<\frac{x^2}{4}
\iff x^{4/5}<\frac{7}{10}
\iff x^4<\left(\frac{7}{10}\right)^5=\frac{16807}{100000},
```

and $`x^4\le(1/2)^4=1/16=0.0625<0.16807`$. In cleared integer form, if $`x=X/D`$ with $`0\le X`$ and $`2X\le D`$, then $`16X^4\le D^4`$, so

```math
100000\,X^4\le 6250\,D^4<16807\,D^4,
```

which is the exact integer certificate kernel-checked in Lean 4. Consequently, for every $`x\in(0,\frac12]`$,

```math
K(x)\ge 1+\frac{x^2}{4}>1+\frac{5}{14}x^{14/5}\ge D(x).
```

At $`x=0`$ we have $`K(0)=D(0)=1`$.

#### Step 2(B): Middle range, $`x\in[\frac12,\frac{39}{40}]`$

Since all Taylor coefficients in the series for $`K`$ are positive, $`K`$ is strictly increasing on $`[0,1]`$, and $`D`$ is increasing as well. Thus, on any rational subinterval $`[a,b]\subset[\frac12,\frac{39}{40}]`$,

```math
K(x)\ge K(a)\quad\text{and}\quad D(x)\le D(b)
\qquad(x\in[a,b]).
```

Hence it suffices to certify $`K(a)^\rho-1-b^\rho>0`$ at each left endpoint $`a`$.

The verifier evaluates $`K(a)`$ by the AGM in 256-bit interval arithmetic. With $`k'=(1-a)/(1+a)`$, $`k=\sqrt{1-k'^2}`$, $`a_0=1`$, $`b_0=k'`$, $`c_0=k`$, and

```math
a_{n+1}=\frac{a_n+b_n}{2},\qquad
b_{n+1}=\sqrt{a_nb_n},\qquad
c_{n+1}=\frac{c_n^2}{2(a_n+b_n)},
```

one has $`E_{\mathrm{ell}}(k)=\mathrm{K}_{\mathrm{ell}}(k)\big(1-\sum_{n=0}^\infty 2^{n-1}c_n^2\big)`$, $`\mathrm{K}_{\mathrm{ell}}(k)=\frac{\pi}{2a_\infty}`$, and $`K(a)=\frac{2}{\pi}(1+a)E_{\mathrm{ell}}(k)`$ where $`E_{\mathrm{ell}}`$ and $`\mathrm{K}_{\mathrm{ell}}`$ are the complete elliptic integrals of the second and first kind. The remainder is bounded rigorously, not heuristically: since $`a_j\ge b_j\ge b_N`$ for $`j\ge N`$ and $`c_{j+1}\le c_j^2/(4b_N)`$, putting $`q_N:=c_N/(4b_N)`$ gives, provided $`2q_N^2<\frac12`$,

```math
c_{N+m}\le 4b_N\,q_N^{2^m},
\qquad
\sum_{j=N+1}^{\infty}2^{j-1}c_j^2\le 2^{N+1}c_{N+1}^2,
\qquad
a_\infty\in[b_N,a_N].
```

The verifier explicitly enforces $`2q_N^2<\frac12`$ and uses this $`b_N`$-certified tail bound in every interval evaluation. An adaptive rational bisection (all branching decisions certified) covers $`[\frac12,\frac{39}{40}]`$ with 80 rational leaves, each satisfying $`K(a)^\rho-1-b^\rho>0`$ (minimum certified margin $`2.65985\times10^{-5}`$).

#### Step 2(C): Near $`x=1`$, $`x\in[\frac{39}{40},1)`$

For $`x\in(0,1)`$ the denominator $`1+x^2+2x\cos\theta`$ is bounded below by $`(1-x)^2>0`$, so differentiation under the integral is valid and gives

```math
K''(x)=\frac{1}{2\pi}\int_0^{2\pi}
\frac{1-\cos^2\theta}{(1+x^2+2x\cos\theta)^{3/2}}\,d\theta
=\frac{1}{2\pi}\int_0^{2\pi}
\frac{\sin^2\theta}{(1+x^2+2x\cos\theta)^{3/2}}\,d\theta>0.
```

Put $`t:=1-x\in(0,\frac{1}{40}]`$ and $`\theta=\pi+\phi`$. Then $`1+x^2+2x\cos\theta=t^2+4x\sin^2(\phi/2)\le t^2+\phi^2`$ for $`\lvert\phi\rvert\le1`$, and $`\sin^2\phi\ge\sin^2(1)\,\phi^2`$ for $`\lvert\phi\rvert\le1`$. Integrating the resulting lower bound over $`\lvert\phi\rvert\le1`$ (the integrand is nonnegative elsewhere) gives

```math
K''(x)\ge \frac{\sin^2 1}{\pi}\int_0^1\frac{u^2}{(t^2+u^2)^{3/2}}\,du
=\frac{\sin^2 1}{\pi}\left[\mathrm{arsinh}\frac{1}{t}-\frac{1}{\sqrt{1+t^2}}\right].
```

Since $`t\le\frac{1}{40}`$, this yields the certified lower bound

```math
K''(x)\ge c_0:=\frac{\sin^2 1}{\pi}\big(\mathrm{arsinh}\,40-1\big)
=0.7622992649\ldots>0.762299.
```

On the other hand, from $`D(x)=(1+x^\rho)^{1/\rho}`$,

```math
D''(x)=(\rho-1)x^{\rho-2}(1+x^\rho)^{1/\rho-2}.
```

Because $`\rho>2`$, on $`x\in[\frac{39}{40},1)`$ we have $`x^{\rho-2}\le1`$, while $`1/\rho-2<0`$ and $`1+x^\rho\ge1+(39/40)^\rho`$; hence

```math
D''(x)\le (\rho-1)\left(1+\left(\frac{39}{40}\right)^\rho\right)^{1/\rho-2}
=0.6311518543\ldots<0.631152.
```

Now define

```math
Q(x):=K(x)-D(x),\qquad x\in[\tfrac{39}{40},1].
```

Then for every $`x\in[\frac{39}{40},1)`$,

```math
Q''(x)=K''(x)-D''(x)
\ge 0.762299-0.631152=0.131147>0.
```

Moreover, at the endpoint $`x=1`$,

```math
K(1)=\frac{4}{\pi},\qquad K(1)=\left(1+1^\rho\right)^{1/\rho}=2^{1/\rho}=D(1),
```

by the definition $`\rho=\ln2/\ln(4/\pi)`$, so $`Q(1)=0`$. For the derivative at $`x=1`$, differentiate under the integral for $`x\in(0,1)`$:

```math
K'(x)=\frac{1}{2\pi}\int_0^{2\pi}
\frac{x+\cos\theta}{\sqrt{1+x^2+2x\cos\theta}}\,d\theta.
```

The integrand is uniformly bounded by $`1`$: indeed

```math
(x+\cos\theta)^2=x^2+2x\cos\theta+\cos^2\theta
\le 1+x^2+2x\cos\theta,
```

so $`\lvert x+\cos\theta\rvert/\sqrt{1+x^2+2x\cos\theta}\le1`$ for every $`x\in(0,1)`$ and every $`\theta`$. By the Dominated Convergence Theorem, as $`x\to1^-`$,

```math
K'(1^-)=\frac{1}{2\pi}\int_0^{2\pi}\sqrt{\frac{1+\cos\theta}{2}}\,d\theta
=\frac{1}{2\pi}\int_0^{2\pi}\left\lvert\cos\frac{\theta}{2}\right\rvert\,d\theta
=\frac{2}{\pi}.
```

Also $`D'(x)=x^{\rho-1}(1+x^\rho)^{1/\rho-1}`$, so

```math
D'(1)=2^{1/\rho-1}=\frac{1}{2}\cdot\frac{4}{\pi}=\frac{2}{\pi},
\qquad\text{hence}\qquad
Q'(1^-)=K'(1^-)-D'(1)=0.
```

Since $`Q''(x)\ge0.131147>0`$ on $`[\frac{39}{40},1)`$, $`Q'`$ is strictly increasing on $`[\frac{39}{40},1)`$; and $`Q'`$ is continuous at $`1`$ with $`Q'(1^-)=0`$. Therefore $`Q'(x)<0`$ on $`[\frac{39}{40},1)`$, so $`Q`$ is strictly decreasing there and, since $`Q(1)=0`$,

```math
Q(x)>Q(1)=0
\qquad\text{for all }x\in[\tfrac{39}{40},1).
```

Thus $`K(x)>D(x)`$ on $`[\frac{39}{40},1)`$. Combining Steps 2(A), 2(B), and 2(C) proves (2). $`\square`$ Step 2.

### Step 3: Sharp threshold and the new exact subregion of Region CII

Steps 1 and 2 at $`r=\rho`$ give, for every finite sequence $`a_1,\dots,a_N\in\mathbb{C}`$,

```math
\left(\sum_{j=1}^N\lvert a_j\rvert^\rho\right)^{1/\rho}
\le \mathbb{E}\left\lvert\sum_{j=1}^N a_j\varepsilon_j\right\rvert,
```

so $`\mathsf{S}_\rho\le1`$; trivially $`\mathsf{S}_\rho\ge1`$, hence $`\mathsf{S}_\rho=1`$.

For $`r\ge\rho`$ (finite), take any $`a\ne0`$, normalize $`\max_j\lvert a_j\rvert=1`$, and use the monotonicity of $`\ell_r`$ norms: for $`1\ge\lvert a_j\rvert`$ one has $`\lvert a_j\rvert^r\le\lvert a_j\rvert^\rho`$, so $`\|a\|_r\le\|a\|_\rho`$ (here $`\|a\|_\rho\ge1`$ because $`\max_j\lvert a_j\rvert=1`$). Since $`\mathbb{E}\lvert\sum a_j\varepsilon_j\rvert\ge\|a\|_\rho`$ by Steps 1–2, we get $`\mathbb{E}\lvert\sum a_j\varepsilon_j\rvert\ge\|a\|_r`$, hence $`\mathsf{S}_r=1`$ for every finite $`r\ge\rho`$. Letting $`r\to\infty`$ gives $`\|a\|_\infty=\max_j\lvert a_j\rvert\le\mathbb{E}\lvert\sum a_j\varepsilon_j\rvert`$ as well, so $`\mathsf{S}_\infty=1`$.

For $`2\le r<\rho`$, the vector $`(1,1)`$ satisfies $`\mathbb{E}\lvert\varepsilon_1+\varepsilon_2\rvert=4/\pi`$ and $`\|(1,1)\|_r=2^{1/r}`$; thus

```math
\mathsf{S}_r\ge \frac{2^{1/r}}{4/\pi}
=\frac{\pi}{4}\,2^{1/r}>1,
```

because $`2^{1/r}>2^{1/\rho}=4/\pi`$ is equivalent to $`r<\rho`$. This proves the threshold statement.

For the subregion, **Theorem 3.1** of the source gives

```math
\mathsf{L}^{\mathbb C}_{1,r}=\mathsf{L}^{\mathbb C}_{r,1}=\mathsf{S}_r
\qquad\text{for all }r\in[2,\infty].
```

In particular, $`\mathsf{L}^{\mathbb C}_{1,\rho}=\mathsf{L}^{\mathbb C}_{\rho,1}=1`$. By **Theorem 2.7** of the source, $`\mathsf{L}^{\mathbb C}_{a,b}=1`$ on Region $`\mathsf{CI}=\{1/a+1/b\le1\}`$. In the coordinates $`u=1/a`$, $`v=1/b`$ with $`u,v\in[0,1]`$, the five constant-one inputs are

```math
(1,w),\quad (w,1),\quad (1,0),\quad (0,1),\quad (0,0),
\qquad w:=\frac{1}{\rho}\in(0,\tfrac12).
```

By **Proposition 2.4** (mixed-norm interpolation in $`(1/a,1/b)`$), whenever $`(u,v)`$ is a convex combination of points at which $`\mathsf{L}^{\mathbb C}=1`$, we have $`\mathsf{L}^{\mathbb C}_{a,b}\le1`$; the reverse inequality $`\mathsf{L}^{\mathbb C}_{a,b}\ge1`$ holds for every $`(a,b)`$ (test the rank-one form $`A(x,y)=x_1y_1`$).

Every $`(u,v)\in[0,1]^2`$ with $`u+v\le1+w`$ lies in the convex hull of those five points. Explicitly, for rational $`u=U/D`$, $`v=V/D`$, $`w=W/D`$ with $`0<W<D`$:

- if $`v\le wu`$, then
  ```math
  (u,v)=\Big(u-\frac{v}{w}\Big)(1,0)+\frac{v}{w}(1,w)+\Big(1-u\Big)(0,0);
  ```
- if $`u\le wv`$, then
  ```math
  (u,v)=\Big(v-\frac{u}{w}\Big)(0,1)+\frac{u}{w}(w,1)+\Big(1-v\Big)(0,0);
  ```
- if $`v\ge wu`$ and $`u\ge wv`$ (in particular $`u+v\le1+w`$), then
  ```math
  (u,v)=\frac{u-wv}{1-w^2}(1,w)+\frac{v-wu}{1-w^2}(w,1)
  +\Big(1-\frac{u+v}{1+w}\Big)(0,0),
  ```
  whose weights are nonnegative precisely because $`u+v\le1+w`$.

Thus $`\mathsf{L}^{\mathbb C}_{a,b}\le1`$, and hence $`\mathsf{L}^{\mathbb C}_{a,b}=1`$, for every $`(a,b)\in[1,\infty]^2`$ with

```math
\frac{1}{a}+\frac{1}{b}\le 1+\frac{1}{\rho}.
```

Since $`w>0`$, this region strictly contains Region $`\mathsf{CI}`$, and the boundary points $`(1,\rho)`$ and $`(\rho,1)`$ lie strictly outside Region $`\mathsf{CI}`$. $`\square`$

---

## What is formally verified where

**Standalone Lean 4.37.1 (`lean/CaroMontoyaLittlewood.lean`, zero Mathlib, 26 kernel-checked theorems, 0 warnings, 0 `sorry`, 0 custom axioms, 0 `native_decide`).** The Lean kernel checks exact integer/rational arithmetic for:

1. The exact pentagon convex-hull geometry: every scaled point $`(U/D,V/D)\in[0,1]^2`$ with $`U+V\le D+W`$ is an explicit nonnegative integer-weight convex combination of $`(1,w),(w,1),(1,0),(0,1),(0,0)`$; Region CI is strictly enlarged; the boundary sample `(10000,3485)/10000` lies in the hull and strictly outside CI.
2. Exact Taylor coefficient arithmetic: recursive numerator/denominator for $`\binom{1/2}{n}`$, positivity and nonvanishing of every squared coefficient, and the first four exact coefficients $`1,\frac14,\frac1{64},\frac1{256}`$.
3. The exact quartic certificate $`100000X^4<16807D^4`$ whenever $`0\le X`$ and $`2X\le D`$ (equivalently $`x^4<(7/10)^5`$ on $`[0,1/2]`$), plus the fifth-power identity $`20^5\cdot16807=14^5\cdot100000`$.
4. Exact $`\pi`$-power certificates $`32\cdot314159^{14}>4^{14}\cdot100000^{14}`$ and $`1024\cdot31416^{29}<4^{29}\cdot10000^{29}`$, yielding $`14/5<\rho<29/10`$ and the $`N=2`$ necessity witness at $`r=14/5`$.
5. Sample-window geometry for $`w_0=3485/10000`$ and the cleared-denominator boundary range $`1<1+w<3/2`$ on the interval $`3485/10000<w<3486/10000`$, the repaired Step 2(C) margin $`762299-631152=131147>0`$, the superseded-bound detector $`287(7623+10000-28694)=-3177377<-3176749`$, and the algebraic numerator identity $`(1+x^2+2xc)-(x+c)^2=1-c^2`$ underlying the Dominated Convergence bound.

**256-bit `mpmath.iv` (`verify/verify_caromontoya.py`).** The transcendental enclosures are certified there: the $`\rho`$ and $`1/\rho`$ intervals; the AGM evaluation of $`K`$ with the explicit $`b_N`$-certified tail on $`[1/2,39/40]`$ (80 rational leaves); the constants $`c_0\ge0.762299`$ and $`D''\le0.631152`$ on $`[39/40,1)`$; the Bessel-$`J_0`$ integral cross-check; adversarial multi-start optimization over $`N=2,\dots,20`$ at $`r=\rho,\rho\pm0.01`$; and 7/7 Red-Beam negative controls.

---

## Machine verification

```bash
bash verify/replay.sh
```

This runs the Python verifier, compiles `lean/CaroMontoyaLittlewood.lean` with Lean 4.37.1, and audits the Lean file with `verify/audit_lean.py --strict-warnings --require-autoimplicit-false`. Expected: exit code 0, verifier `PASS` with 7/7 Red-Beam controls, Lean audit `PASS` with `0` warnings and `uninhabited_structures=[]`.

Verifier output highlights:

- $`\rho = 2.869408590744966550674906297\ldots`$, $`1/\rho = 0.3485038705276812019567\ldots`$.
- Step 2(A): $`(1/2)^{\rho-2}\le0.547371190519<0.717352147686\le\rho/4`$; Bernoulli chain $`(5/14)(1/2)^{14/5}\le0.0512811765624<0.0625\le(1/4)(1/2)^2`$.
- Step 2(B): 80 rational leaves, minimum $`K(a)^\rho-1-b^\rho\ge2.6598519\times10^{-5}`$.
- Step 2(C): $`c_0\ge0.76229926490294`$, $`D''\le0.63115185436846`$, $`Q''\ge0.13114741053448>0`$; $`Q(1)=0`$ and $`Q'(1^-)=0`$ enclose zero.
- Bessel-$`J_0`$: $`\mathbb{E}\lvert\varepsilon_1+\varepsilon_2\rvert=1.273240182`$ vs $`4/\pi=1.273239545`$; $`\mathbb{E}\lvert\varepsilon_1+\varepsilon_2+\varepsilon_3\rvert=1.57459724`$ vs direct 2D grid $`1.57459727`$.
- Adversarial optimization over $`N=2,\dots,20`$: max ratio $`0.9999994994`$ at $`r=\rho`$; $`1.0008446617`$ at $`r=\rho-0.01`$ (strict violation); $`0.9991609138`$ at $`r=\rho+0.01`$.
- Red-Beam controls: RB1 $`r=\rho-0.01`$ ratio $`\ge1.00084516268>1`$; RB2 $`r=2.86`$ ratio $`\ge1.00079499461`$ and $`P_{2.86}(0.99)\le-0.004169215`$; RB3 Gaussian limit $`2/\sqrt{\pi}\approx1.12838`$; RB4 superseded Step 2(C) bound $`\le-3.176749<0`$; RB5 $`N=3`$ threshold $`2.41985343<\rho`$; RB6 planted $`K-10^{-3}`$ corruption rejected; RB7 real Rademacher at $`r=100`$ ratio $`\ge1.00695555006>1`$.
