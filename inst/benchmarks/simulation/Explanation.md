# Simulation design and subspace recovery

This guide complements the simulation and benchmarking vignette and the supplementary methods of the SJD manuscript.

## Step 1: Invent the true subspaces

We create nine mutually orthogonal subspaces. Each is represented by a `p × 2` matrix with two orthonormal gene-loading vectors. These describe two gene-expression patterns.

We create them by QR on a random Gaussian, sliced from one big orthonormal basis (so they're all mutually perpendicular — this matters for identifiability):

- **A** — 1 brick
- **B₁, B₂** — 2 bricks
- **C₁, C₂** — 2 bricks
- **D₁₁, D₁₂, D₂₁, D₂₂** — 4 bricks

These nine subspaces define the known ground truth. 

## Step 2: Assign bricks to datasets to define "common" and "partial"

We build **4 separate matrices**, one per dataset.

Here's the assignment table. The design is 2×2: two "systems" (i = in vivo / in vitro) × two "technologies" (j = single-cell / bulk):

| Dataset | i, j | Gets these bricks |
|---|---|---|
| 1 | (1,1) | **A** + **B₁** + **C₁** + **D₁₁** |
| 2 | (1,2) | **A** + **B₁** + **C₂** + **D₁₂** |
| 3 | (2,1) | **A** + **B₂** + **C₁** + **D₂₁** |
| 4 | (2,2) | **A** + **B₂** + **C₂** + **D₂₂** |

- **A appears in all 4 rows** → "common"
- **B₁ appears in datasets 1 and 2 only** → "partially shared" Those are the two in-vivo datasets.
- **C₁ appears in datasets 1 and 3** → partially shared, the two single-cell datasets.
- **D₁₁ appears in dataset 1 only** → "individual/unique."

## Step 3: Build each dataset

For dataset 1, with n cells:

```
Y₁ = A·(scores) + B₁·(scores) + C₁·(scores) + D₁₁·(scores) + noise
```

```r
Qbig <- qr.Q(qr(matrix(rnorm(p * 18), p, 18)))   # one big orthonormal basis
# then sliced into nine p x 2 blocks
```

Each "scores" is a fresh `2 × n` random matrix — how strongly each cell expresses those 2 patterns. So `A·scores` is `(p×2)·(2×n)` = a `p×n` matrix.

## Step 4: Hand the 4 matrices to the methods

Each method gets the same 4 matrices and tries to figure out which patterns are shared.

The grouped decomposition methods are supplied with the known experimental design using the `group` argument:

```r
group <- list(
  c(1,2,3,4),   # grouping 1: look here for something common to all
  c(1,2),       # grouping 2: shared by datasets 1 & 2   (B1)
  c(3,4),       # grouping 3: shared by datasets 3 & 4   (B2)
  c(1,3),       # grouping 4: shared by datasets 1 & 3   (C1)
  c(2,4),       # grouping 5: shared by datasets 2 & 4   (C2)
  1, 2, 3, 4    # groupings 6-9: each dataset's individual effect
)
comp_num <- rep(2, 9)   # ask for 2 components from each grouping
```

**How each method works:**

- **sepPCA**: PCA on each dataset separately. Ignores the grouping entirely; each matrix just gets its own top-variance directions. Each effect is scored on a dataset that actually contains it (A, B₁, C₁, D₁₁ on dataset 1; B₂ on dataset 3; C₂ on dataset 2; each D on its own dataset).

- **twoStageLCA**:
  - *Stage 1*: PCA on each matrix separately, giving Û₁, Û₂, Û₃, Û₄, each dataset's estimated signal space.
  - *Stage 2*: form

$$
H = \widehat{U}_1\widehat{U}_1^{\top}
  + \widehat{U}_2\widehat{U}_2^{\top}
  + \widehat{U}_3\widehat{U}_3^{\top}
  + \widehat{U}_4\widehat{U}_4^{\top}.
$$

For a unit direction $\mathbf{a}$, with $\|\mathbf{a}\|_2 = 1$:

- If $\mathbf{a}$ lies in the common space $A$, it belongs to the column spaces of **all four** $\widehat{U}_i$, so $\mathbf{a}^{\top}H\mathbf{a} \approx 4$.
- If $\mathbf{a}$ lies in a partial space ($B$ or $C$), it belongs to **two**, so $\mathbf{a}^{\top}H\mathbf{a} \approx 2$.
- If $\mathbf{a}$ lies in an individual space ($D$), it belongs to **one**, so $\mathbf{a}^{\top}H\mathbf{a} \approx 1$.

Thus the leading eigenvectors of H estimate A. After removing these directions, repeat over datasets {1,2} to estimate B₁, and continue sequentially through the user-defined matrix groupings. In the idealized unweighted setting with exact subspaces, the eigenvalues reflect the number of datasets containing a direction. In the implementation, the leading left singular vectors of the concatenated loading matrices identify the common directions.

- **concatPCA**: concatenates the matrices belonging to each user-defined grouping and performs PCA separately for that grouping. Unlike the structured joint and two-stage methods, it does not jointly constrain components across groupings.

- **jointPCA**: performs a global optimization of loadings and scores for all matrix groupings simultaneously.



## Step 5: Score

Compare the recovered subspace with the corresponding planted subspace for each of the nine effects. If $Q$ and $\widehat Q$ are orthonormal bases of the true and recovered subspaces with ranks $r$ and $\widehat r$, then

$$
\mathrm{SA} = \frac{\lVert \widehat Q^{\top}Q \rVert_*}{\max(r,\widehat r)}.
$$

The nuclear norm is the sum of the singular values; SA ranges from zero for orthogonal subspaces to one for identical subspaces. Note that SA is a nuclear-norm-based, maximum-rank-normalised quantity; it is neither an infinity norm nor a difference-over-sum ratio. The metric code also defines a minimum-cosine principal-angle diagnostic; the reported recovery metric is SA.

For separate PCA, only the two leading PCs of a dataset containing the relevant effect are evaluated. The common subspace is evaluated using dataset 1. This is a matched component-budget comparison, not a test of whether a full PCA basis contains the effect.

---

## Why separate PCA can mix shared and dataset-specific variation

Dataset 1 contains four bricks, each contributing roughly equal variance. PCA on that one matrix returns the **highest-variance directions**, but no direction is more "important" than another, so the top PCs come out as an arbitrary mixture of A, B₁, C₁, and D₁₁ mixed together. There's no information *within a single matrix* that says "these 2 dimensions are the shared ones." That information only exists in **comparing across matrices** — A is identifiable precisely because it's the thing that recurs in all four. One matrix alone can't see recurrence.

When several effects have similar strengths, separate PCA has no information about their recurrence across matrices. It can nevertheless recover a dataset-specific subspace effectively when that subspace dominates variation in the dataset. Recovery by all methods depends on the strength of the signal relative to noise.

## What p is

**p = the number of genes.** In the low-dim case p = 50, high-dim p = 500. Real RNA-seq would be ~20,000.

## How much variance is common? 

### Structurally

A is 2 of the 18 planted signal dimensions — **one ninth** of the total signal
structure. Within any *single* dataset, A is 2 of that dataset's 8 signal
dimensions (A + B + C + D, each of dimension 2) — **one quarter**.

### By variance 

Each effect's score covariance is drawn as `diag(runif(d, 1, 2) * p)` and then all
four are scaled by a common factor to hit the target SNR. Since all four are drawn
from the same distribution, they contribute approximately equal variance in expectation under the equal-weight design. The covariance draws and finite sample realizations make the actual shares vary. The other variance-mixing configurations change the relative weights of A, B, C and D before common SNR scaling.

Measured over 2,000 simulated draws:

| Effect | Share of each dataset's signal variance |
|---|---|
| A (common) | **25.1%** |
| B_i (partial) | 24.9% |
| C_j (partial) | 25.1% |
| D_ij (individual) | 24.8% |

Each is 25% ± 0.2 percentage points.

> *"The common effect contributes approximately 25% of each dataset's
> signal variance in the equal-weight design — the four effects have equal weights by construction — and SNR
> controls signal versus noise on top of that."*
