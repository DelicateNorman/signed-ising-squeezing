# Audit of the squeezing bounds

## Normalization and subsets

The pulse generator uses Pauli matrices with the factor 1/2 stated on page 1. The parameter uses the actual polarization. The transverse covariance uses real parts of inner products. This matters when orders k and k+1 produce an identical spin-flip label but differ by a phase of i.

For k = 3 under nonnegative couplings, the diagonal sum over centers already supports the lower estimate of Eq. (2) by applying Cauchy to the list of individual terms. The additional common-triple term is then counted only for distinct centers. The diagonal bound need not hold with signed angles. Two centers and three shared leaves with a single negative edge give exact cancellation. The support-size bound after aggregating identical labels is still valid.

## Limiting procedure

The bound for each fixed order is uniform in graph size and angles. For rows with many deleted entries the powers from a fixed number of selected sines cannot offset the remaining product of cosines. For retained entries a repeated-index error is controlled by the squared norm times a power of the absolute sum. The original polarization is used throughout, including at sites with many deletions.

For a bounded scaled objective the polarization stays bounded away from zero. The limiting field law has a Gaussian moment, making the series in two independent copies absolutely integrable. Using Jensen separately on odd powers of a signed field would be invalid. Convexity is used on the exponential of the product of independent copies. Only after finite-order lower bounds are established is the order cutoff taken to infinity.

The lower construction of the triple contribution needs the common product cutoff squared to be smaller than d/N. The chosen d^(−2/3) is o(d^(−1/2)). The graph construction uses a common random set of differences, so degree is identical at every vertex, even if its value fluctuates between realizations. Coloring the dependence graph for each nonzero shift leaves at most seven independent subfamilies per shift. The bound is simultaneous over all shifts. The explicit characteristic-two construction supplies a second family on a subsequence.

## Independent checks

We compared direct computational-basis propagation with the subset expansion, including irregular signed graphs and angles near the cutoff. We separately computed the two minima at 85 decimal digits using numerical differentiation. The finite samples use binomial sums and direct diagonalization in the second calculation. The interval verification uses 190 derivative bisections, differences of integer powers and a stable determinant formula for the smaller eigenvalue.

For the eight-spin sign enumeration the graph has 16 edges. Direct multiplication of signed adjacency matrices gives the common-neighbor contributions. The edge sign sum squared and the two off-diagonal sums of the matrix square form 162 classes. An exact rational determinant test at 29/100 separates the two uniform assignments from all other assignments. This is a statement at one tangent magnitude on one graph. It does not imply unrestricted optimality at eight spins.

The gap between the signed lower bound and the nonnegative optimum remains unresolved.
