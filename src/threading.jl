@inline function _use_threads(n::Int, min_work::Int)::Bool
    return Threads.nthreads() > 1 && n >= min_work
end

@inline function _fft_num_threads(n_cells::Int, min_cells::Int = 262_144)::Int
    return _use_threads(n_cells, min_cells) ? Threads.nthreads() : 1
end

@inline function _partition_range(n::Int, nchunks::Int, c::Int)::UnitRange{Int}
    q, r = divrem(n, nchunks)
    lo = (c - 1) * q + min(c - 1, r) + 1
    hi = lo + q + (c <= r ? 1 : 0) - 1
    return lo:hi
end

@inline function _mul_adj_col!(y, rv, nzv, A, x, j::Int)
    s = zero(eltype(y))
    @inbounds @simd for ptr in nzrange(A, j)
        s += nzv[ptr] * x[rv[ptr]]
    end
    @inbounds y[j] = s
    return nothing
end

@noinline function _mul_adj_threaded!(y, rv, nzv, A, x, ncols::Int)
    Threads.@threads for j in 1:ncols
        _mul_adj_col!(y, rv, nzv, A, x, j)
    end
    return nothing
end

function _threaded_mul_adj!(
        y::AbstractVector, A::SparseMatrixCSC, x::AbstractVector;
        min_nnz::Int = 16_384
    )
    rv = rowvals(A)
    nzv = nonzeros(A)
    ncols = size(A, 2)
    if _use_threads(nnz(A), min_nnz) && ncols >= 2 * Threads.nthreads()
        _mul_adj_threaded!(y, rv, nzv, A, x, ncols)
    else
        for j in 1:ncols
            _mul_adj_col!(y, rv, nzv, A, x, j)
        end
    end
    return y
end

function _spmv_pair_fwd!(y, x, u, p::Tuple{<:SparseMatrixCSC, <:SparseMatrixCSC}, t)
    return _threaded_mul_adj!(y, p[2], x; min_nnz = 32_768)
end

function _spmv_pair_adj!(x, y, u, p::Tuple{<:SparseMatrixCSC, <:SparseMatrixCSC}, t)
    return _threaded_mul_adj!(x, p[1], y; min_nnz = 32_768)
end
