compare the var explained, correl, RMSD, MRB, not compared to R matrix, but to GRG where G = I_p - 11'/p where p is number of traits (-B), so in the resulting folder compare/, pls output the comparison with both GRG and R matrices for diff pcoa methods.



> **Clarifying covariance assumptions**
> 
> I need to clarify that the indices may have switched: the same tip-level covariance structure can be expressed across traits using a generic covariance matrix \(R\). If the underlying log values have tip covariance \(C_{tt}\), the centered feature covariance becomes \(G C_{tt} G\), where \(G\) performs the centering operation. I should state the row-sum constraints explicitly, since centered data have rows summing to zero. If \(X\) is already CLR-transformed, its row means are zero; otherwise, I need to distinguish log covariance from evolutionary CLR covariance.

Ah—**you mean centering across traits within the same species**, not across species.

For one fixed species, let \(X_i,X_j\) be two traits and
\[
\bar X=\frac1p\sum_{k=1}^{p}X_k,
\qquad
\Sigma_{ij}=\operatorname{Cov}(X_i,X_j),
\]
where \(p\) is the number of traits. Then

\[
\boxed{
\operatorname{Cov}(X_i-\bar X,\;X_j-\bar X)
=
\Sigma_{ij}
-\frac1p\sum_k\Sigma_{ik}
-\frac1p\sum_k\Sigma_{kj}
+\frac1{p^2}\sum_{k,\ell}\Sigma_{k\ell}.
}
\]

In matrix form, with \(G=I_p-\mathbf1\mathbf1^\top/p\),

\[
\boxed{\operatorname{Cov}(GX)=G\Sigma G.}
\]

### For CLR specifically

CLR centers **log abundances**, so take \(X_i=\log A_i\). Consequently,

\[
\boxed{
\operatorname{Cov}(\operatorname{clr}(A))
=
G\,\operatorname{Cov}(\log A)\,G.
}
\]

**If \(R\) denotes the covariance of the log traits before CLR**, the answer is **\(GRG\), not generally \(R\)**. Under a phylogenetic model where the log-trait covariance at tip \(t\) is \(C_{tt}R\), it is instead \(C_{tt}GRG\).

**If \(R\) already denotes the evolutionary covariance of CLR traits**, that centering is already incorporated: \(GRG=R\), and the covariance at tip \(t\) is \(C_{tt}R\).

So the key is whether your \(R\) is defined **before or after CLR**.
