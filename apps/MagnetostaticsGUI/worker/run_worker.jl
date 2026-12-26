using MagnetostaticsWorker
using Strata

function _parse_args(args::Vector{String})
    shm_name = ""
    max_solves = Int64(0)
    parent_pid = Int32(0)
    for a in args
        if startswith(a, "--shm=")
            shm_name = a[7:end]
        elseif startswith(a, "--max-solves=")
            v = tryparse(Int64, a[14:end])
            v !== nothing && (max_solves = max(v, Int64(0)))
        elseif startswith(a, "--parent-pid=")
            v = tryparse(Int32, a[14:end])
            v !== nothing && (parent_pid = v)
        end
    end
    return (; shm_name, max_solves, parent_pid)
end

function main(args::Vector{String})::Cint
    opts = _parse_args(args)
    isempty(opts.shm_name) && error("--shm=<name> is required")
    b = Strata.shm_attach(opts.shm_name)
    try
        run_worker_loop(b; max_solves = opts.max_solves, parent_pid = opts.parent_pid)
    finally
        Strata.shm_close!(b)
    end
    return Cint(0)
end

exit(main(ARGS))
