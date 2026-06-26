# Computing Relative Volumes of Metabolic Polytopes via Simulated Annealing and Constrained Riemannian Hamiltonian Monte Carlo

## 1. Preliminaries

### 1.1 Metabolic Network Polytopes

A constraint-based metabolic network model at steady state is defined by the stoichiometric matrix
\(S \in \mathbb{R}^{m \times d}\) and a vector of lower and upper bounds \(\ell, u \in \mathbb{R}^d\). The
feasible flux space is the convex polytope

\[
P = \{\, v \in \mathbb{R}^d \mid S v = 0,\; \ell \leq v \leq u \,\}.
\tag{1}
\]

Such polytopes are typically of high dimension (up to \(10^5\) variables) and are often highly
ill-conditioned, with condition numbers reaching \(10^6\) or higher [Kook et al., 2022]. A fundamental
computational task is to determine the fraction of the feasible flux space that satisfies an additional
linear inequality \(c^{\mathsf{T}}v \leq c_0\) for some cost vector \(c \in \mathbb{R}^d\) and threshold
\(c_0 \in \mathbb{R}\). Formally, we wish to compute the relative volume

\[
\rho = \frac{\operatorname{vol}(P \cap H_0)}{\operatorname{vol}(P)},
\qquad H_0 = \{\, v \in \mathbb{R}^d \mid c^{\mathsf{T}}v \leq c_0 \,\}.
\tag{2}
\]

Since exact volume computation is #P-hard for explicit polytopes [Dyer & Frieze, 1988], we resort to
randomized approximation. Importantly, we do not require the absolute volume of any body; we only
need the ratio \(\rho\).

### 1.2 Notation

We denote by \(\operatorname{vol}(K)\) the \(d\)-dimensional Lebesgue measure of a full-dimensional
convex body \(K \subset \mathbb{R}^d\). For a polytope \(P\) defined by equalities
\(S v = 0\), we work in the affine subspace \(\mathcal{A} = \{v \mid S v = 0\}\) of dimension
\(d' = d - \operatorname{rank}(S)\); all volumes are understood as the \(d'\)-dimensional volume
within \(\mathcal{A}\). For simplicity of notation we write \(d\) for the effective dimension.

---

## 2. Method: Simulated Annealing over Halfspace Constraints

Our method adapts the Multiphase Monte Carlo (MMC) framework with simulated annealing introduced
by Chalkis et al. [2023] for general volume computation. The key insight is to replace the ball-based
or H-polytope-based sequence of bodies with a sequence of parallel halfspaces that interpolate
between the target halfspace \(H_0\) and the full polytope \(P\).

### 2.1 Telescopic Product of Volume Ratios

Define a family of parallel halfspaces parameterized by a scalar \(t \in \mathbb{R}\):

\[
H(t) = \{\, v \in \mathbb{R}^d \mid c^{\mathsf{T}}v \leq t \,\}.
\tag{3}
\]

Let \(t_0 = c_0\) be the target threshold. Define a monotonically increasing sequence of thresholds

\[
t_0 < t_1 < t_2 < \dots < t_n,
\]

where \(t_n\) is chosen sufficiently large so that \(P \subseteq H(t_n)\), i.e.,
\(H(t_n) \cap P = P\). Each threshold defines an intersection body

\[
P_i = P \cap H(t_i), \qquad i = 0, 1, \dots, n.
\tag{4}
\]

By construction, we have the chain of inclusions

\[
P_0 \subset P_1 \subset \cdots \subset P_{n-1} \subset P_n = P.
\]

The relative volume (2) can then be expressed as the telescopic product

\[
\rho = \frac{\operatorname{vol}(P_0)}{\operatorname{vol}(P)}
     = \frac{\operatorname{vol}(P_0)}{\operatorname{vol}(P_1)}
       \cdot \frac{\operatorname{vol}(P_1)}{\operatorname{vol}(P_2)}
       \cdots \frac{\operatorname{vol}(P_{n-1})}{\operatorname{vol}(P_n)}.
\tag{5}
\]

Equivalently, setting

\[
r_i = \frac{\operatorname{vol}(P_i)}{\operatorname{vol}(P_{i+1})}, \qquad i = 0, \dots, n-1,
\tag{6}
\]

we have \(\rho = \prod_{i=0}^{n-1} r_i\).

Each individual ratio \(r_i\) can be estimated by **rejection sampling**: sample \(N\) approximately
uniform points from the larger body \(P_{i+1}\) and count the number \(k\) that fall in the smaller body
\(P_i\). The estimator \(\hat{r}_i = k / N\) is unbiased for \(r_i\) and, by the Central Limit Theorem,
asymptotically normal with variance \(r_i(1-r_i)/N\).

### 2.2 Annealing Schedule for Halfspace Constraints

The key challenge is to determine the sequence \(\{t_i\}_{i=1}^{n-1}\) such that each ratio
\(r_i \in [r, r+\delta]\) with high probability, where \(r\) and \(\delta\) are user-specified
cooling parameters. We adapt the annealing schedule of Chalkis et al. [2023, Algorithm 5] from
scaled copies of a body \(C\) to the halfspace parameterization.

**Step 1: Initialization.** Determine \(t_{\min} = t_0 = c_0\) (the target) and \(t_{\max}\) such that
\(P \subseteq H(t_{\max})\). A practical choice for \(t_{\max}\) is

\[
t_{\max} = \max_{v \in P} \; c^{\mathsf{T}}v,
\tag{7}
\]

which can be obtained by solving a linear program (LP):

\[
\max_{v} \; c^{\mathsf{T}}v \quad \text{s.t.} \quad S v = 0,\; \ell \leq v \leq u.
\]

Let \(t^*\) denote the threshold of the *smallest* body (other than \(P_0\)) in the MMC sequence. We
determine \(t^*\) by binary search in \([t_{\min}, t_{\max}]\) such that the volume ratio

\[
\frac{\operatorname{vol}(P \cap H(t^*))}{\operatorname{vol}(P)} \in [r, r+\delta]
\]

with high probability. This is verified using the statistical tests described in Section 2.3. Set
\(t_n = t^*\) and \(P_n = P \cap H(t^*)\) — this is the last body whose ratio to \(P\) is directly
estimable.

**Step 2: Iterative construction.** Starting from \(i = 0\) with \(P_0 = P\) (or equivalently,
starting from \(i = n\) and moving toward \(P_0\)), we construct intermediate bodies. For each
step \(i\), given \(P_i\), we perform binary search in the interval \([t^*, t_{i-1}]\) (where
\(t_0 = t_{\max}\)) to find a threshold \(t_i\) such that both the U-test and L-test (defined below)
are satisfied for the pair \((P_i, P \cap H(t_i))\). That is, we require

\[
\frac{\operatorname{vol}(P \cap H(t_i))}{\operatorname{vol}(P_i)} \in [r, r+\delta]
\]

with high probability. We then set \(P_{i+1} = P \cap H(t_i)\).

**Step 3: Termination.** The process terminates at step \(k\) when the L-test confirms that

\[
\frac{\operatorname{vol}(P_k)}{\operatorname{vol}(P_0)} \geq r
\]

with high probability, where \(P_0 = P \cap H(t_0)\) is the target body. At this point we set
\(n = k\) and \(P_n = P_k\).

### 2.3 Statistical Tests for Volume Ratios

Following Chalkis et al. [2023, Section 4.1], we employ two one-tailed t-tests to verify that each
volume ratio lies in the desired interval.

Let \(P_A \subset P_B\) be two nested convex bodies with unknown volume ratio
\(\theta = \operatorname{vol}(P_A) / \operatorname{vol}(P_B)\). Sample \(\nu N\) approximately
uniform points from \(P_B\) and partition them into \(\nu\) sublists of length \(N\). For each sublist
\(j = 1, \dots, \nu\), compute the empirical ratio

\[
\hat{\theta}_j = \frac{|\{ \text{points of sublist } j \text{ that lie in } P_A \}|}{N}.
\tag{8}
\]

Under the normal approximation (valid when \(N \theta (1-\theta) > 10\)), the \(\hat{\theta}_j\) are
approximately i.i.d. \(\mathcal{N}(\theta, \theta(1-\theta)/N)\). Let \(\bar{\theta}\) and \(s\) denote
the sample mean and standard deviation of \(\{\hat{\theta}_j\}_{j=1}^{\nu}\).

**U-test (Upper bound test).** We test the null hypothesis
\(H_0^{\text{U}}: \theta \geq r + \delta\) against \(H_1^{\text{U}}: \theta < r + \delta\). The null is
rejected at significance level \(\alpha\) if

\[
\bar{\theta} \leq r + \delta - t_{\nu-1, \alpha} \frac{s}{\sqrt{\nu}},
\tag{9}
\]

where \(t_{\nu-1,\alpha}\) is the upper \(\alpha\)-quantile of Student's t-distribution with \(\nu-1\)
degrees of freedom.

**L-test (Lower bound test).** We test the null hypothesis
\(H_0^{\text{L}}: \theta \leq r\) against \(H_1^{\text{L}}: \theta > r\). The null is rejected at
significance level \(\alpha\) if

\[
\bar{\theta} \geq r + t_{\nu-1, \alpha} \frac{s}{\sqrt{\nu}}.
\tag{10}
\]

When both null hypotheses are rejected, we conclude with confidence \(1-\alpha\) that
\(\theta \in [r, r+\delta]\). The parameters recommended by Chalkis et al. [2023] are \(r = 0.1\),
\(\delta = 0.05\), \(\alpha = 0.10\), \(\nu = 10\), and \(N = 125\) (or \(N = 120\) when perfect
uniform sampling is available).

**Probabilistic guarantees.** Under the assumption of perfect uniform sampling, the annealing
schedule terminates with constant probability (Chalkis et al. [2023, Theorem 2]), and the number of
phases \(n\) satisfies

\[
n = O\!\left( \log_{1/r} \frac{\operatorname{vol}(P)}{\operatorname{vol}(P_0)} \right)
\tag{11}
\]

with high probability (Chalkis et al. [2023, Propositions 3–4]). When the sandwiching ratio of
\(P\) with respect to the halfspace family is bounded, we have \(n = O(d \log d)\) in the worst case.
In practice, for metabolic polytopes with a well-chosen objective direction \(c\), the number of
phases is often much smaller.

### 2.4 Ratio Estimation with Sliding Window Convergence

Once the sequence \(\{P_i\}_{i=0}^{n}\) is fixed, we estimate each ratio \(r_i\) using the rejection
sampling procedure with the sliding window convergence test of Cousins & Vempala [2016, Section 3.3].
For each pair \((P_i, P_{i+1})\) with \(P_i \subset P_{i+1}\):

1. Generate a stream of approximately uniform points \(\{x_1, x_2, \dots\}\) from \(P_{i+1}\) using
   Constrained Riemannian Hamiltonian Monte Carlo (Section 3).
2. For each point \(x_j\), test membership in \(P_i\) by checking \(c^{\mathsf{T}}x_j \leq t_i\).
   Let \(I_j = \mathbf{1}[x_j \in P_i]\) be the indicator.
3. Maintain the sequence of cumulative running averages:
   \[
   \hat{r}_k = \frac{1}{k} \sum_{j=1}^{k} I_j, \qquad k = 1, 2, \dots
   \tag{12}
   \]
4. Store the last \(W\) values of \(\hat{r}_k\) in a sliding window. At each step \(k \geq W\), let
   \[
   W_{\max} = \max_{k-W+1 \leq i \leq k} \hat{r}_i, \qquad
   W_{\min} = \min_{k-W+1 \leq i \leq k} \hat{r}_i.
   \tag{13}
   \]
5. Declare convergence when the relative spread of the window satisfies
   \[
   \frac{W_{\max} - W_{\min}}{W_{\max}} \leq \frac{\epsilon_i}{2},
   \tag{14}
   \]
   where \(\epsilon_i\) is the error budget allocated to the \(i\)-th ratio.

**Rationale.** If the random variables \(I_j\) were independent, then \(\hat{r}_k \to r_i\) almost surely
by the law of large numbers, and a standard confidence interval would determine the required sample
size. However, the points generated by CRHMC are highly dependent (they form a Markov chain), and
the best-known theoretical bounds on mixing time are far too pessimistic for practical use
[Cousins & Vempala, 2016]. The sliding window provides a practical heuristic: it detects when the
sequence of running averages has stabilized to within an \(\epsilon_i/2\) relative band, at which point
the cumulative estimate is unlikely to change by more than \(\epsilon_i\) with further sampling.
When the window values are all within \(\epsilon_i/2\) relative distance of each other, the current
estimate \(\hat{r}_k\) is taken as the ratio.

**Window size.** Following Cousins & Vempala [2016, Figure 2], we set
\[
W = 4d^2 + 500,
\tag{15}
\]
where \(d\) is the effective dimension of the polytope. The quadratic term accounts for the mixing
time of the Markov chain in higher dimensions: a larger window reduces the risk of false positives
(premature convergence) at the cost of more sampling. The constant offset of 500 ensures a minimum
window size in low dimensions. The experimental results in Cousins & Vempala [2016, Section 4] show
that this choice yields reliable convergence across a range of convex bodies and dimensions.

**Trade-off.** The sliding window heuristic offers a practical advantage: it rapidly detects
convergence once the running averages stabilize, without requiring a priori knowledge of the mixing
time or the ratio value \(r_i\). The drawback is the possibility of false positives — declaring
convergence before the chain has truly mixed. A larger window reduces this risk but increases the
number of points sampled per ratio. The relationship between window size and accuracy is empirical;
Cousins & Vempala [2016] note that it is "unclear how to obtain a good bound on the probability of
failure with relation to the window size" and the choice is based on experimental validation.

**Error splitting.** By a standard error propagation argument for the telescopic product
[Cousins & Vempala, 2016], if each of the \(n\) ratios is estimated with relative error
\(\epsilon_i = \epsilon / \sqrt{n}\), then the product estimate has relative error at most \(\epsilon\).
Formally,
\[
\epsilon_i = \frac{\epsilon}{\sqrt{n}}, \qquad i = 0, \dots, n-1.
\tag{16}
\]

To avoid numerical overflow, the final estimate is computed in log-space:
\[
\log \rho = \sum_{i=0}^{n-1} \log \hat{r}_i.
\tag{17}
\]

---

## 3. Constrained Riemannian Hamiltonian Monte Carlo for Rejection Sampling

### 3.1 Overview of CRHMC

Each rejection sampling step requires generating approximately uniform points from a convex body of
the form \(P \cap H(t)\), where \(P\) is the metabolic polytope (1) and \(H(t)\) is a halfspace. We
employ the Constrained Riemannian Hamiltonian Monte Carlo (CRHMC) algorithm of Kook et al. [2022],
which is specifically designed for sampling from distributions of the form

\[
e^{-f(x)} \quad \text{subject to} \quad A x = b,\; x \in K,
\tag{18}
\]

where \(f\) is a convex function, \(A \in \mathbb{R}^{m \times n}\) has full row rank, and \(K\) is a
convex body. For uniform sampling, we set \(f(x) = 0\). The additional halfspace constraint
\(c^{\mathsf{T}}x \leq t\) is incorporated by adding one row to the inequality constraints defining
\(K\).

### 3.2 Key Properties

**Affine invariance.** CRHMC employs a position-dependent Riemannian metric
\(M(x) = Q(x)^{\mathsf{T}} g(x) Q(x)\), where \(g(x) = \nabla^2 \varphi(x)\) is the Hessian of a
self-concordant barrier \(\varphi\) for the convex body \(K\), and \(Q(x)\) is the orthogonal
projection onto the null space of the constraint Jacobian. This construction makes the sampling
**invariant under affine transformations** of the ambient space [Kook et al., 2022; Lee & Vempala,
2018]. Consequently, **no rounding pre-processing is required** — the sampler mixes efficiently even
on extremely skinny polytopes, which is precisely the situation that arises when intersecting a
metabolic polytope with a nearly-tight halfspace.

**Condition-number independence.** The mixing rate of CRHMC is provably independent of the
condition number of the target distribution [Kook et al., 2022, Appendix D]. This is in stark
contrast to first-order methods (MALA, basic HMC) and geometric random walks (Hit-and-Run, Ball
walk, Billiard walk), whose mixing times scale polynomially with the condition number or the
sandwiching ratio. For metabolic networks with condition numbers as large as \(10^6\), this property
is essential.

**Sparsity preservation.** The CRHMC implementation in PolytopeSampler preserves the sparsity
pattern of the stoichiometric matrix \(S\), using sparse Cholesky decompositions and efficient
computation of leverage scores [Kook et al., 2022, Section 2.2]. This yields a per-step complexity
that scales sub-quadratically with the dimension in practice, enabling sampling from models with
over \(10^5\) variables.

**Empirical performance.** On metabolic network benchmarks (including RECON1, RECON2, and RECON3D),
CRHMC achieves a sampling time per effective sample that is up to \(1000\times\) faster than
coordinate hit-and-run with rounding [Kook et al., 2022, Table 1]. The mixing rate (steps per
effective sample) is empirically sub-linear in dimension, scaling as \(O(d^{0.52})\).

### 3.3 Hamiltonian Dynamics on the Intersection Body

For the constrained setting, the Hamiltonian is defined on the manifold \(\mathcal{M} = \{x : Ax = b\}
\cap \operatorname{int}(K)\) equipped with the Riemannian metric \(g(x) = \nabla^2 \varphi(x)\). The
constrained Hamiltonian is (Kook et al. [2022, Eq. 2.5]):

\[
\mathcal{H}(x, v) = f(x) + \frac{1}{2} v^{\mathsf{T}} M(x)^{\dagger} v
                    + \frac{1}{2} \log \operatorname{pdet} M(x)
                    + \lambda(x, v)^{\mathsf{T}}(Ax - b),
\tag{19}
\]

where \(M(x)^{\dagger}\) is the Moore-Penrose pseudo-inverse of the local metric and
\(\operatorname{pdet}\) denotes the pseudo-determinant. For the special case of affine constraints
\(A x = b\), the Hamiltonian simplifies considerably (Kook et al. [2022, Lemma 4]) to a form that
requires only sparse linear system solves.

The dynamics are discretized using the **implicit midpoint method**, which is reversible and
symplectic (hence measure-preserving) on Riemannian manifolds [Hairer et al., 2006]. A Metropolis
filter corrects for discretization error, ensuring that the stationary distribution is exactly the
target.

### 3.4 Using PolytopeSampler for Rejection Sampling

The MATLAB package `PolytopeSampler` [Kook et al., 2022] provides the function
`sample(P, N)` which draws \(N\) (approximately) independent uniform points from a polytope \(P\)
defined by equality constraints \(A_{\text{eq}} x = b_{\text{eq}}\), inequality constraints
\(A_{\text{ineq}} x \leq b_{\text{ineq}}\), and bounds \(\ell \leq x \leq u\). The sampler
automatically:

1. Finds an initial feasible interior point via analytic center computation,
2. Runs CRHMC with adaptive step size,
3. Terminates when the effective sample size (ESS) reaches \(N\), using the
   \(\hat{R}\) convergence diagnostic.

For our application, each body \(P_i = P \cap H(t_i)\) is defined by augmenting the inequality
constraints of \(P\) with the row \(c^{\mathsf{T}} x \leq t_i\). The sampling call is thus
`sample(P_i, N)` where the polytope structure specifies the appropriate constraints.

The rejection step is straightforward: to estimate
\(r_i = \operatorname{vol}(P_i) / \operatorname{vol}(P_{i+1})\), sample \(N\) points from
\(P_{i+1}\) and count the number for which \(c^{\mathsf{T}}x \leq t_i\).

---

## 4. Complete Algorithm

We now present the complete procedure for computing the relative volume \(\rho\).

---

**Algorithm 1: Relative Volume via Halfspace Simulated Annealing**

**Input:**
- Polytope \(P = \{v \mid Sv = 0,\; \ell \leq v \leq u\}\) (metabolic network)
- Cost vector \(c \in \mathbb{R}^d\) and target threshold \(c_0 \in \mathbb{R}\)
- Target relative error \(\epsilon > 0\)
- Cooling parameters \(r = 0.1\), \(\delta = 0.05\)
- Significance level \(\alpha = 0.10\)
- Degrees of freedom \(\nu = 10\), sample size \(N = 125\)
- Sliding window size \(W = 4d^2 + 500\) (effective dimension \(d\))

**Output:** Estimate \(\hat{\rho}\) of \(\operatorname{vol}(P \cap H_0) / \operatorname{vol}(P)\) with
relative error \(\leq \epsilon\).

---

**Step 1: Preprocessing.**
1. Reduce \(P\) to its full-dimensional representation in the affine subspace
   \(\mathcal{A} = \{v \mid Sv = 0\}\) following the procedure in
   [Chalkis et al., 2023, Section 5]. Let \(\bar{d}\) be the effective dimension.
2. Compute \(t_{\max} = \max_{v \in P} c^{\mathsf{T}}v\) via LP.
3. Set \(t_{\min} = c_0\).

**Step 2: Annealing schedule — Initialization.**
Binary search in \([t_{\min}, t_{\max}]\) for \(t^*\) such that both
\(\text{U-test}(P \cap H(t^*), P)\) and \(\text{L-test}(P \cap H(t^*), P)\) are successful
(i.e., the ratio \(\operatorname{vol}(P \cap H(t^*)) / \operatorname{vol}(P)\) lies in
\([r, r+\delta]\) with high probability).

Set \(P_n \leftarrow P \cap H(t^*)\) and record \(t_n \leftarrow t^*\).

**Step 3: Annealing schedule — Iterative construction.**
Initialize \(i \leftarrow 0\), \(P_0^{\text{curr}} \leftarrow P\), \(t_{\text{curr}} \leftarrow t_{\max}\).

**while** \(\text{L-test}(P_0^{\text{curr}}, P \cap H(t_0))\) is unsuccessful **do**
1. Binary search in \([t^*, t_{\text{curr}}]\) for \(t\) such that both
   \(\text{U-test}(P_0^{\text{curr}}, P \cap H(t))\) and
   \(\text{L-test}(P_0^{\text{curr}}, P \cap H(t))\) are successful.
2. Set \(P_{i+1} \leftarrow P \cap H(t)\), \(t_{i+1} \leftarrow t\).
3. \(i \leftarrow i + 1\), \(t_{\text{curr}} \leftarrow t\).
   (If stopping criterion in Step 4 is met, break.)

**Step 4: Termination check.**
If \(\text{L-test}(P_i, P \cap H(t_0))\) is successful — i.e.,
\(\operatorname{vol}(P \cap H(t_0)) / \operatorname{vol}(P_i) \geq r\) with high probability — then
set \(k \leftarrow i\) and go to Step 5. Otherwise, continue Step 3.

**Step 5: Volume ratio estimation.**
Compute per-ratio error budget \(\epsilon_i = \epsilon / \sqrt{k+1}\) via (16).

**for** \(i = 0, \dots, k\):
Estimate \(r_i = \operatorname{vol}(P_i) / \operatorname{vol}(P_{i+1})\) (where \(P_{k+1} = P\))
using the sliding window method of Cousins & Vempala [2016, Section 3.3] with CRHMC as the
uniform sampler:

1. Initialize counter \(j \leftarrow 0\), count_in \(\leftarrow 0\), converged \(\leftarrow\) false.
2. **while** converged is false and \(j < W\) **do**:
   - \(j \leftarrow j + 1\)
   - Generate a point \(x_j\) from \(P_{i+1}\) via CRHMC (one step of the `Sampler`).
   - If \(c^{\mathsf{T}}x_j \leq t_i\) (i.e., \(x_j \in P_i\)), set count_in \(\leftarrow\) count_in + 1.
   - Compute running average \(\hat{r}_j =\) count_in \(/\; j\).
   - Push \(\hat{r}_j\) onto the sliding window queue.
3. **while** converged is false **do**:
   - \(j \leftarrow j + 1\)
   - Generate point \(x_j\), update count_in, compute \(\hat{r}_j\), push to window.
   - Compute \(W_{\max} = \max\{\hat{r}_{j-W+1}, \dots, \hat{r}_j\}\),
     \(W_{\min} = \min\{\hat{r}_{j-W+1}, \dots, \hat{r}_j\}\).
   - If \((W_{\max} - W_{\min}) / W_{\max} \leq \epsilon_i / 2\), set converged \(\leftarrow\) true.
4. Set \(\hat{r}_i \leftarrow \hat{r}_j\).

**Step 6: Assemble result.**
Compute

\[
\log \hat{\rho} = \sum_{i=0}^{k} \log \hat{r}_i,
\qquad
\hat{\rho} = \exp(\log \hat{\rho}).
\]

Return \(\hat{\rho}\).

---

**Remark 1 (Sampling budget).** Each call to the U-test and L-test in Steps 2–4 requires
\(\nu N = 1250\) points from the larger body. The ratio estimation in Step 5 uses adaptive stopping
based on the sliding window: the chain runs until the last \(W\) cumulative averages stabilize to
within \(\epsilon_i/2\) relative spread. In the worst case, at least \(W\) points are needed per ratio
(required to fill the window). Cousins & Vempala [2016] report that this heuristic converges with
\(O(d^2)\) oracle calls per phase in practice.

**Remark 2 (Parallelization).** The `PolytopeSampler` supports multi-worker parallel sampling via
MATLAB's Parallel Computing Toolbox. Independent chains can be run in parallel to accelerate each
sampling call. Moreover, different volume ratios can be estimated concurrently once the sequence is
fixed.

---

## 5. Discussion

### 5.1 Why This Approach Is Advantageous

**No rounding required.** Traditional volume computation algorithms (e.g., CoolingGaussian [Cousins
& Vempala, 2016]) require the input polytope to be in near-isotropic position, necessitating an
expensive rounding pre-processing step. For metabolic polytopes intersected with halfspaces, the
resulting bodies \(P_i\) can be arbitrarily skinny, making rounding particularly challenging. CRHMC
bypasses this requirement entirely due to its affine invariance.

**Efficiency on metabolic networks.** The stoichiometric matrix \(S\) is typically very sparse (e.g.,
the RECON3D human metabolic network has 48,187 non-zeros for 13,543 variables). CRHMC exploits this
sparsity natively, whereas traditional random walks (Hit-and-Run, Billiard walk) require operations
on the dense full-dimensional representation after preprocessing.

**Scalability.** CRHMC has been demonstrated on polytopes with over \(10^5\) variables [Kook et al.,
2022, Figure 3.3]. Combined with the simulated annealing schedule that requires only \(O(\log R)\)
phases (where \(R\) is the volume ratio between the largest and smallest body), the overall method
scales well to genome-scale metabolic models.

### 5.2 Practical Considerations

- **Choice of \(r\) and \(\delta\).** Smaller values of \(r\) (e.g., 0.05) increase the number of phases
  \(n\) but make each ratio easier to estimate (fewer points needed per ratio). Larger values
  (e.g., 0.2) reduce \(n\) but require more points per ratio. The values \(r = 0.1\), \(\delta = 0.05\)
  are well-tested in practice.

- **Starting point for CRHMC.** Each body \(P_i\) requires an interior feasible point to initialize
  the CRHMC sampler. The analytic center of \(P\) (computed once during preprocessing) is feasible
  for all \(P_i\) when \(t_i\) is not too restrictive. For the tightest bodies near \(P_0\), a fresh
  interior point may need to be computed via the Lewis center or analytic center routines provided
  by PolytopeSampler.

- **Cost vector alignment.** The efficiency of the method depends on how rapidly the volume changes
  as the halfspace threshold \(t\) varies. If \(c\) is aligned with a "thin" direction of \(P\), the
  number of phases \(n\) may be small. If \(c\) is aligned with a "thick" direction, \(n\) may be
  larger but each ratio is easier to estimate.

### 5.3 Relationship to Prior Work

This method synthesizes two recent advances:

1. The **simulated annealing schedule with statistical tests** from Chalkis et al. [2023], which
   provides a principled way to construct the sequence of bodies and estimate volume ratios with
   guaranteed error bounds.

2. The **Constrained Riemannian HMC sampler** from Kook et al. [2022], which provides efficient,
   affine-invariant sampling from polytopes defined by equality and inequality constraints, without
   requiring rounding.

The key novelty in our setting is the **use of parallel halfspaces as the cooling body family**
(rather than scaled balls or H-polytopes), which is the natural parameterization for the problem of
computing the volume fraction on one side of a cutting plane.

---

## References

- A. Chalkis, I. Z. Emiris, and V. Fisikopoulos. *A Practical Algorithm for Volume Estimation
  based on Billiard Trajectories and Simulated Annealing.* ACM Journal of Experimental
  Algorithmics, 28(1):1–34, 2023.

- Y. Kook, Y. T. Lee, R. Shen, and S. S. Vempala. *Sampling with Riemannian Hamiltonian Monte
  Carlo in a Constrained Space.* Advances in Neural Information Processing Systems (NeurIPS),
  35, 2022.

- Y. T. Lee and S. S. Vempala. *Convergence Rate of Riemannian Hamiltonian Monte Carlo and Faster
  Polytope Volume Computation.* Proceedings of STOC, 2018.

- B. Cousins and S. Vempala. *A Practical Volume Algorithm.* Mathematical Programming
  Computation, 8(2):133–160, 2016.

- M. Dyer and A. Frieze. *On the Complexity of Computing the Volume of a Polyhedron.* SIAM
  Journal on Computing, 17(5):967–974, 1988.
