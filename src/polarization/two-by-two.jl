# Plain 2×2 products shared by the fiber layer and the solver.

# Compute the 2×2 product C = A · B from eight scalar entries, returning
# the four entries of C in row-major order.
@inline function _mul2x2(a11, a12, a21, a22, b11, b12, b21, b22)
    c11 = a11 * b11 + a12 * b21
    c12 = a11 * b12 + a12 * b22
    c21 = a21 * b11 + a22 * b21
    c22 = a21 * b12 + a22 * b22
    return c11, c12, c21, c22
end

# The 2×2 product A · B as a static 2×2, by `_mul2x2`: plain multiplies and adds in
# a fixed order, so its rounding does not depend on where the compiler inlines it
# (a static product's `muladd` is fused or not by context).
@inline function _mul22(A::AbstractMatrix, B::AbstractMatrix)
    c11, c12, c21, c22 = _mul2x2(A[1, 1], A[1, 2], A[2, 1], A[2, 2],
                                 B[1, 1], B[1, 2], B[2, 1], B[2, 2])
    return SMatrix{2,2}(c11, c21, c12, c22)
end

# Closed-form `J \ G` for 2×2 via the adjugate (cofactor) formula. Pure
# arithmetic — no pivoting comparison — so it lifts through MCM `Particles`,
# unlike the generic `\` whose `lu` partial pivot compares pivot magnitudes with
# a bare `>`. Algebraically identical to `J \ G`; used by `pmd_generator` for the
# 2×2 Jones/sensitivity case (cf. the closed-form 2×2 exp used for the same
# reason).
function _solve_2x2(J::AbstractMatrix, G::AbstractMatrix)
    det = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
    # inv(J) = (1/det) * [ J22 -J12; -J21  J11 ]
    i11 =  J[2, 2] / det
    i12 = -J[1, 2] / det
    i21 = -J[2, 1] / det
    i22 =  J[1, 1] / det
    return [
        i11*G[1, 1]+i12*G[2, 1]  i11*G[1, 2]+i12*G[2, 2];
        i21*G[1, 1]+i22*G[2, 1]  i21*G[1, 2]+i22*G[2, 2]
    ]
end
