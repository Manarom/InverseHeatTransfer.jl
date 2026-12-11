
using StaticArrays: StaticVector, SVector, MVector

"""
    fill_tridiag!(M::Tridiagonal{T,Vector{T}},Fm1::V,F::V,Fp1::V,a0,am1,a,ap1) where V <: AbstractVector{T} where T


Fills three-diagonal matrix from three vectors combination:

upper diagonal = ap1 * Fm1
main diagonal = a0 + a * F
lower diagonal = am1 * Fm1
"""
function fill_tridiag!(M::Tridiagonal{T,Vector{T}},
                                    Fm1::AbstractVector{T} ,F::AbstractVector{T} ,
                                    Fp1::AbstractVector{T} ,a0,am1,a,ap1)  where T

    @. M.dl = am1*Fm1
    @. M.d = a0 + a*F
    @. M.du = ap1*Fp1
    return nothing
end
function fill_tridiag!(M::Tridiagonal{T,Vector{T}},Fm1::AbstractVector{T},F::AbstractVector{T},Fp1::AbstractVector{T},a0,am1,a,ap1,k::Int)  where T
    M.dl[k] = am1*Fm1[k]
    M.d[k] = a0 + a*F[k]
    M.du[k] = ap1*Fp1[k]
    return nothing
end
function fill_tridiag_sym!(M::Tridiagonal{T,Vector{T}},F::AbstractVector{T}, a0,am1,a,ap1, k::Int)  where T
    M.d[k] = a0 + a * F[k]
    M.dl[k] = am1 * F[k]
    M.du[k] = ap1 * F[k]
    return nothing
end

function tridiag_sum(Fm1::AbstractVector{T},F::AbstractVector{T}, Fp1::AbstractVector{T}, a0, am1, a, ap1, k::Int) where T
    return a0 + am1*Fm1[k] +  a*F[k] + ap1*Fp1[k]
end

"""
    tridiag_vect_prod!(b::AbstractVector{T},Fm1::AbstractVector{T},
                                    F::AbstractVector{T}, Fp1::AbstractVector{T}, a0, 
                                    am1, a, ap1,N::Int)  where T

fills the vector b = M*b as M = Tridiagonal(Fm1*am1, a0 + a*F, Fp1*ap1) , N is the length of b

"""
function tridiag_mul!(b::AbstractVector{T},
                                    Fm1::AbstractVector{T},F::AbstractVector{T}, Fp1::AbstractVector{T}, 
                                    a0, am1, a, ap1)  where T
    N = length(F)
    (N == length(b) &&  N - 1 == length(Fp1) && N - 1 == length(Fm1)) || throw(DimensionMismatch("incosistent dimentions"))

    bm1 = b[1]

    b[1] = (a0 + a * F[1]) * b[1] + ap1 * Fp1[1] * b[2]
    # 
    @inbounds @fastmath for ii in 2 : N - 1
        b1, b2, b3 = bm1, b[ii], b[ii + 1]
        f1, f2, f3 = Fm1[ii - 1],F[ii],Fp1[ii] 
        b[ii] = am1 * b1 * f1 + b2*(a0 + a*f2) + ap1 *b3 *f3
        bm1 = b2
    end
    b[N] = am1 * bm1 * Fm1[N - 1]  + b[N]*(a0 + a*F[N]) 

    return nothing
end

"""
    column_sym_tridiag_mul!(b::AbstractVector{T}, F::AbstractVector{T}, a0, a, a1)  where T

Fills vector b with the result of its product with square tridiagonal matrix with `column symmetry`

`Column symmetry` means that the matrix has the following structure of `i`'th row: 

``M[i,:] = [..., a1*F[i], a0 + a*F[i], a1*F[i], ...]``

``M[1,:] = [ a0 + a*F[1], a1*F[1], ...]``

``M[end,:] = [..., a1*F[end], a0 + a*F[end]]``

b <= M*b as M = Tridiagonal(F*ap1, a0 + a*F, F*ap1)

!!! modifies b
"""
function column_sym_tridiag_mul!(b::AbstractVector{T}, F::AbstractVector{T}, a0, a, a1)  where T
    N = length(F)
    (N > 0 && N == length(b) ) || throw(DimensionMismatch("incosistent dimentions"))
    bm1 = b[1]
    b[1] = (a0 + a*F[1])*b[1] + a1*F[1]*b[2]
    # @fastmath 
    @inbounds @fastmath for ii in 2 : N - 1
        b1, b2, b3 = bm1, b[ii], b[ii + 1]
        f = F[ii]
        b[ii] = a1 * (b1 + b3) * f + b2 * ( a0 + a * f )
        bm1 = b2
    end

    b[N] = b[N] * ( a0 + a * F[N] ) + a1 * bm1 * F[N] 

    return nothing
end
"""
    column_sym_tridiag_muladd!(b::AbstractVector{T},c::AbstractVector{T},
                                    F::AbstractVector{T}, a0, a, a1)  where T



Adds to vector b the result of square tridiagonal matrix with `column symmetry` multiplication by vector ```c```

`Column symmetry` means that the matrix has the following structure of `i`'th row: 

``M[i,:] = [..., a1*F[i], a0 + a*F[i], a1*F[i], ...]``

``M[1,:] = [ a0 + a*F[1], a1*F[1], ...]``

``M[end,:] = [..., a1*F[end], a0 + a*F[end]]``

b =b + M*c as M = Tridiagonal(F*ap1, a0 + a*F, F*ap1)

"""
function column_sym_tridiag_muladd!(b::AbstractVector{T},c::AbstractVector{T},
                                    F::AbstractVector{T}, a0, a, a1)  where T
    N = length(F)
    (N > 1 && N == length(c) && N == length(b)) || throw(DimensionMismatch("incosistent dimentions"))

    b[1] += (a0 + a * F[1]) * c[1] + a1 * F[1] * c[2]


    @inbounds @simd for ii in 2 : N - 1   # it is safe to use @simd here since all loops iterations can be run in parallel
        c1, c2, c3 = c[ii - 1], c[ii], c[ii + 1]
        f = F[ii]
        b[ii] += a1*(c1 + c3)*f + c2*(a0 + a*f)
    end

    b[N] += c[N] * ( a0 + a*F[N] ) + a1 * c[N - 1] * F[N] 

    return nothing
end

"""
    tridiag_vect_prod!(b::AbstractVector{T},Fm1::AbstractVector{T},
                                    F::AbstractVector{T}, Fp1::AbstractVector{T}, a0, 
                                    am1, a, ap1)  where T

fills the vector b <= M*c + b 
as M = Tridiagonal(Fm1*am1, a0 + a*F, Fp1*ap1)
Only `b` is modified
"""
function tridiag_muladd!(b::AbstractVector{T},c::AbstractVector{T}, Fm1::AbstractVector{T},
                                    F::AbstractVector{T}, Fp1::AbstractVector{T}, a0, 
                                    am1, a, ap1)  where T
    N = length(F) 
    (N==length(c) && N == length(b) && N - 1 == length(Fp1) && N - 1 == length(Fm1)) || throw(DimensionMismatch("incosistent dimentions"))


    b[1] += (a0 + a*F[1])*c[1] + ap1 * Fp1[1]*c[2]

    @inbounds @simd for ii in 2 : N - 1
        c1, c2, c3 = c[ii - 1], c[ii], c[ii + 1]
        f1, f2, f3 = Fm1[ii - 1], F[ii], Fp1[ii] 
        b[ii] += am1 * c1 * f1+ c2 * (a0 + a * f2) + ap1 * c3 * f3
    end

    b[N] += am1 * c[N - 1] * Fm1[N - 1]  +  c[N] * (a0 + a * F[N]) 

    return nothing
end

tridiag_sum(Fm1, F, Fp1, a0, am1, a, ap1) = a0 + am1*Fm1   +  a*F + ap1*Fp1
"""
    tridiag_sum(Fm1::StaticVector, F::StaticVector, Fp1::StaticVector, a0, am1, a, ap1)

Return the elementwise sum ``a0 + am1*Fm1 + a*F + ap1*Fp1`` as a static vector.
All three input vectors must have the same length.
"""
tridiag_sum(Fm1::StaticVector{N,T1}, F::StaticVector{N,T2},
            Fp1::StaticVector{N,T3}, a0, am1, a, ap1) where {N,T1,T2,T3} =
    @. a0 + am1*Fm1 + a*F + ap1*Fp1


"""
    tridiag_ldiv!( dl::AbstractVector{T}, d::AbstractVector{T}, du::AbstractVector{T}, rhs::AbstractVector{T}) where T

Solves the ``Mx = rhs`` using Thomas algorithm

Where ``M`` is a tridiagoanl matrix, provided as three vectors
of its diagonals of the corresponding size
The solution is filled into ``rhs``

# Arguments 
- dl - lower diagonal (N-1)
- d - main diagonal (N)
- du - upper diagonal (N-1)
- rhs - righthand side (N)

!!!Matrix diagonals ``dl,du, d`` and ``rhs`` are to be modified

"""
function tridiag_ldiv!( dl::AbstractVector{T}, d::AbstractVector{T}, du::AbstractVector{T}, rhs::AbstractVector{T}) where T
    n = length(rhs)
    (n == length(d) && n == length(dl) + 1 && n == length(du) + 1) || error(DimensionMismatch("All d and rhs must be of the same size and dl and du must be one element smaller"))

    @inbounds @fastmath for i = 1 : n - 1
        fact = dl[i] / d[i]           # Elimination factor
        d[i+1] -= fact * du[i]        # Update next diagonal
        rhs[i+1] -= fact * rhs[i]     # Update next RHS
    end
    
    # Back substitution
    rhs[n] = rhs[n] / d[n]
    @inbounds @fastmath  for i = n - 1 : -1 : 1
        rhs[i] = (rhs[i] - du[i] * rhs[i+1]) / d[i]
    end
    
    return rhs
end

"""
    tridiag_ldiv!(M::Tridiagonal{T,Vector{T}}, rhs::AbstractVector{T}) where T

Where ``M`` is a tridiagoanl matrix
The solution is filled into ``rhs``


!!!Both matrix ``M`` and the ``rhs`` are to be modified
"""
tridiag_ldiv!(M::Tridiagonal{T,Vector{T}}, rhs::AbstractVector{T}) where T = tridiag_ldiv!(M.dl,M.d,M.du, rhs)

"""
    column_sym_tridiag_ldiv!(rhs::AbstractVector{T}, work::AbstractVector{T}, F::AbstractVector{T}, a1::T, a0::T, a::T) where T

Solves the ``Mx = rhs`` using Thomas algorithm 
where ``M`` is a tridiagoanl matrix with columnwise symmetry
``M = Tridiagonal(Fm1*am1, a0 + a*F, Fp1*ap1)``
filling the result into ``rhs`` 

# Arguments 
- rhs - righthand side
- work - intermediate vector storage of the same size as F
- F - a vector with the same size as he main diagonal of ``M``
- a1, a0, a - coefficients

!!!``F, work`` and ``rhs`` are to be modified
"""
function column_sym_tridiag_ldiv!(rhs::AbstractVector{T}, 
    work::AbstractVector{T}, F::AbstractVector{T},
     a1::T, a0::T, a::T) where T
    
     n = length(rhs)
    (n == length(work) && n == length(F) ) || error(DimensionMismatch("All `F`, `rhs` and `work` must be of the same size"))
    @inbounds @fastmath for i in 1 : n 
        work[i] = a1 *  F[i] # upper diagonal indexing
        F[i] = a0 + a *  F[i]
    end  
   @inbounds @fastmath for i in 1 : n - 1                  # save original F[i]
        fact = work[i + 1] / F[i]    # subdiagonal[i] / diagonal[i]
        F[i+1] -= fact * work[i] # update next diagonal  
        rhs[i+1] -= fact * rhs[i]     # update RHS
    end
    
    rhs[n] /= F[n]
    @inbounds @fastmath for i in n-1:-1:1
        rhs[i] = (rhs[i] - work[i] * rhs[i+1]) / F[i]
    end
    
    return rhs
end

allocate_tridiagonal(N::Int, T::DataType) = Tridiagonal(Vector{T}(undef, N - 1),Vector{T}(undef, N),Vector{T}(undef, N - 1))

"""
    central_finite_difference(n)

Returns central finite difference first order derivative matrix 
"""
function central_finite_difference(n)
    if size(CentralDifference[],1) != n
         CentralDifference[] = Tridiagonal(fill(-1.0, n - 1),fill(0.0, n), fill(1.0, n - 1))   
    end  
    return  CentralDifference[]
end

"""
    fill_tridiag(Fm1::StaticVector, F::StaticVector, Fp1::StaticVector, a0, am1, a, ap1)

Build the lower, main, and upper diagonals of a tridiagonal matrix from static
vectors. The input lengths must be `N-1`, `N`, and `N-1`, respectively.

Returns `(dl, d, du)` as static vectors without modifying the inputs.
"""
function fill_tridiag(Fm1::StaticVector{N1,T}, F::StaticVector{N,T},
                      Fp1::StaticVector{N2,T}, a0, am1, a, ap1) where {N1,N,N2,T}
    (N == N1 + 1 && N == N2 + 1) ||
        throw(DimensionMismatch("inconsistent dimensions"))
    dl = SVector{N1,T}(am1 .* Fm1)
    d = SVector{N,T}(a0 .+ a .* F)
    du = SVector{N2,T}(ap1 .* Fp1)
    return dl, d, du
end

"""
    fill_tridiag(dl::StaticVector, d::StaticVector, du::StaticVector,
                 Fm1::StaticVector, F::StaticVector, Fp1::StaticVector,
                 a0, am1, a, ap1, k)

Return new static diagonal vectors with the `k`th lower, main, and upper
diagonal entries filled from `Fm1`, `F`, and `Fp1`. The input diagonals are
preserved; returns `(dl, d, du)`.
"""
function fill_tridiag(dl::StaticVector{N1,T}, d::StaticVector{N,T},
                      du::StaticVector{N2,T}, Fm1::StaticVector{N1,T},
                      F::StaticVector{N,T}, Fp1::StaticVector{N2,T},
                      a0, am1, a, ap1, k::Int) where {N1,N,N2,T}
    (N == N1 + 1 && N == N2 + 1) || throw(DimensionMismatch("inconsistent dimensions"))
    dl_out, d_out, du_out = MVector(dl), MVector(d), MVector(du)
    dl_out[k] = am1 * Fm1[k]
    d_out[k] = a0 + a * F[k]
    du_out[k] = ap1 * Fp1[k]
    return SVector(dl_out), SVector(d_out), SVector(du_out)
end

"""
    fill_tridiag_sym(dl::StaticVector, d::StaticVector, du::StaticVector,
                     F::StaticVector, a0, am1, a, ap1, k)

Return new static diagonal vectors with the `k`th entries filled using `F[k]`.
The input diagonals are preserved; returns `(dl, d, du)`.
"""
function fill_tridiag_sym(dl::StaticVector{N1,T}, d::StaticVector{N,T},
                          du::StaticVector{N2,T}, F::StaticVector{N,T},
                          a0, am1, a, ap1, k::Int) where {N1,N,N2,T}
    (N == N1 + 1 && N == N2 + 1) || throw(DimensionMismatch("inconsistent dimensions"))
    dl_out, d_out, du_out = MVector(dl), MVector(d), MVector(du)
    d_out[k] = a0 + a * F[k]
    dl_out[k] = am1 * F[k]
    du_out[k] = ap1 * F[k]
    return SVector(dl_out), SVector(d_out), SVector(du_out)
end

"""
    tridiag_mul(b::StaticVector, Fm1::StaticVector, F::StaticVector,
                Fp1::StaticVector, a0, am1, a, ap1)

Return the product of the tridiagonal operator defined by `Fm1`, `F`, `Fp1`,
and the coefficients with `b`, as a new static vector. Inputs are not modified.
"""
function tridiag_mul(b::StaticVector{N,T}, Fm1::StaticVector{N1,T},
                     F::StaticVector{N,T}, Fp1::StaticVector{N2,T},
                     a0, am1, a, ap1) where {N,N1,N2,T}
    (N == length(F) && N - 1 == length(Fp1) && N - 1 == length(Fm1)) ||
        throw(DimensionMismatch("inconsistent dimensions"))
    out = MVector(b)
    @inbounds for i in 1:N
        value = (a0 + a * F[i]) * b[i]
        i > 1 && (value += am1 * Fm1[i-1] * b[i-1])
        i < N && (value += ap1 * Fp1[i] * b[i+1])
        out[i] = value
    end
    return SVector(out)
end

"""
    column_sym_tridiag_mul(b::StaticVector, F::StaticVector, a0, a, a1)

Return the product of the column-symmetric tridiagonal operator defined by `F`
and `a0`, `a`, and `a1` with `b`, as a new static vector.
"""
function column_sym_tridiag_mul(b::StaticVector{N,T}, F::StaticVector{N,T},
                                a0, a, a1) where {N,T}
    (N > 0 && N == length(F)) || throw(DimensionMismatch("inconsistent dimensions"))
    out = MVector(b)
    @inbounds for i in 1:N
        value = (a0 + a * F[i]) * b[i]
        i > 1 && (value += a1 * F[i] * b[i-1])
        i < N && (value += a1 * F[i] * b[i+1])
        out[i] = value
    end
    return SVector(out)
end

"""
    column_sym_tridiag_muladd(b::StaticVector, c::StaticVector,
                              F::StaticVector, a0, a, a1)

Return `b` plus the product of the column-symmetric tridiagonal operator
defined by `F` and the coefficients with `c`, as a new static vector.
"""
function column_sym_tridiag_muladd(b::StaticVector{N,T}, c::StaticVector{N,T},
                                   F::StaticVector{N,T}, a0, a, a1) where {N,T}
    (N > 1 && N == length(c) && N == length(F)) ||
        throw(DimensionMismatch("inconsistent dimensions"))
    out = MVector(b)
    @inbounds for i in 1:N
        value = (a0 + a * F[i]) * c[i]
        i > 1 && (value += a1 * F[i] * c[i-1])
        i < N && (value += a1 * F[i] * c[i+1])
        out[i] += value
    end
    return SVector(out)
end

"""
    tridiag_muladd(b::StaticVector, c::StaticVector, Fm1::StaticVector,
                   F::StaticVector, Fp1::StaticVector, a0, am1, a, ap1)

Return `b` plus the product of the tridiagonal operator defined by `Fm1`, `F`,
`Fp1`, and the coefficients with `c`, as a new static vector.
"""
function tridiag_muladd(b::StaticVector{N,T}, c::StaticVector{N,T},
                        Fm1::StaticVector{N1,T}, F::StaticVector{N,T},
                        Fp1::StaticVector{N2,T}, a0, am1, a, ap1) where {N,N1,N2,T}
    (N == length(c) && N == length(F) &&
     N - 1 == length(Fp1) && N - 1 == length(Fm1)) ||
        throw(DimensionMismatch("inconsistent dimensions"))
    out = MVector(b)
    @inbounds for i in 1:N
        value = (a0 + a * F[i]) * c[i]
        i > 1 && (value += am1 * Fm1[i-1] * c[i-1])
        i < N && (value += ap1 * Fp1[i] * c[i+1])
        out[i] += value
    end
    return SVector(out)
end

"""
    tridiag_ldiv(dl::StaticVector, d::StaticVector, du::StaticVector, rhs::StaticVector)

Solve the tridiagonal system with diagonals `dl`, `d`, and `du` and right-hand
side `rhs` using the Thomas algorithm.

Returns `(d_work, solution)` as static vectors. The inputs are not modified.
"""
function tridiag_ldiv(dl::StaticVector{N1,T}, d::StaticVector{N,T},
                      du::StaticVector{N2,T}, rhs::StaticVector{N,T}) where {N1,N,N2,T}
    (N == N1 + 1 && N == N2 + 1) ||
        throw(DimensionMismatch("All d and rhs must be of the same size and dl and du must be one element smaller"))
    d_out, rhs_out = MVector(d), MVector(rhs)
    @inbounds for i in 1:N-1
        fact = dl[i] / d_out[i]
        d_out[i+1] -= fact * du[i]
        rhs_out[i+1] -= fact * rhs_out[i]
    end
    rhs_out[N] /= d_out[N]
    @inbounds for i in N-1:-1:1
        rhs_out[i] = (rhs_out[i] - du[i] * rhs_out[i+1]) / d_out[i]
    end
    return SVector(d_out), SVector(rhs_out)
end

"""
    column_sym_tridiag_ldiv(rhs::StaticVector, work::StaticVector,
                            F::StaticVector, a1, a0, a)

Solve a column-symmetric tridiagonal system using the Thomas algorithm.

Returns `(solution, work_out, F_out)` as static vectors; the inputs are
preserved.
"""
function column_sym_tridiag_ldiv(rhs::StaticVector{N,T}, work::StaticVector{N,T},
                                 F::StaticVector{N,T}, a1::T, a0::T, a::T) where {N,T}
    rhs_out, work_out, F_out = MVector(rhs), MVector(work), MVector(F)
    @inbounds for i in 1:N
        work_out[i] = a1 * F_out[i]
        F_out[i] = a0 + a * F_out[i]
    end
    @inbounds for i in 1:N-1
        fact = work_out[i+1] / F_out[i]
        F_out[i+1] -= fact * work_out[i]
        rhs_out[i+1] -= fact * rhs_out[i]
    end
    rhs_out[N] /= F_out[N]
    @inbounds for i in N-1:-1:1
        rhs_out[i] = (rhs_out[i] - work_out[i] * rhs_out[i+1]) / F_out[i]
    end
    return SVector(rhs_out), SVector(work_out), SVector(F_out)
end
