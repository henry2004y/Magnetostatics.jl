using MagnetostaticsWorker
using Strata
using Test

function _send_task!(host::Strata.ShmBridge, task_id::Int32; grid_n::Int64 = Int64(10))
    Strata.shm_send_cmd!(host, Strata.ShmCommand(
        Strata.SHM_CMD_SET_PARAM; param_id = WPARAM_TASK, arg_i64 = Int64(task_id),
    ))
    Strata.shm_send_cmd!(host, Strata.ShmCommand(
        Strata.SHM_CMD_SET_PARAM; param_id = WPARAM_GRID_N, arg_i64 = grid_n,
    ))
    Strata.shm_send_cmd!(host, Strata.ShmCommand(
        Strata.SHM_CMD_SET_PARAM; param_id = WPARAM_NOISE, arg_f64 = 0.0,
    ))
    Strata.shm_send_cmd!(host, Strata.ShmCommand(
        Strata.SHM_CMD_ACTION; arg_i64 = WACT_SOLVE,
    ))
    return nothing
end

@testset "MagnetostaticsWorker" begin
    @testset "All 6 solvers via in-memory ShmBridge" begin
        host, worker = Strata.shm_create_inmemory(mg_shm_spec())
        st = WorkerEngineState()
        for tid in Int32(1):Int32(6)
            _send_task!(host, tid; grid_n = Int64(10))
            @test worker_handle_step!(st, worker)
            @test Strata.shm_acquire!(host)
            sc = Strata.shm_reader_scalars(host)
            meta = Strata.shm_reader_meta(host)
            @test sc[16] == 1.0
            @test Int32(round(sc[1])) == tid
            @test meta.tex_valid == Int32(1)
            @test meta.series_valid_len == Int32(128)
            @test isfinite(sc[3]) && sc[3] >= 0.0
            @test isfinite(sc[4])
            @test Strata.shm_reader_table_cell(host, 1, 1) == "Solver"
            @test !isempty(Strata.shm_reader_table_cell(host, 1, 2))
        end
        Strata.shm_close!(worker)
        Strata.shm_close!(host)
    end

    @testset "Cross-process OS ShmBridge smoke" begin
        mktempdir() do tmp
            shm_name = "/mgt_" * string(getpid()) * "_" *
                string(time_ns() & 0xfff, base = 16)
            host = Strata.shm_create(shm_name, mg_shm_spec())
            worker_dir = normpath(joinpath(@__DIR__, ".."))
            script_path = joinpath(worker_dir, "run_worker.jl")
            julia_exe = joinpath(Sys.BINDIR, Base.julia_exename())
            log_path = joinpath(tmp, "mg_worker_test.log")
            try
                @test Strata.shm_spawn_worker(
                    script_path, shm_name;
                    project_dir = worker_dir,
                    julia_exe = julia_exe,
                    log_path = log_path,
                    host = host,
                )
                _send_task!(host, WORKER_TASK_RECON_GSR; grid_n = Int64(10))
                got = false
                t_start = time()
                while time() - t_start < 120.0
                    if Strata.shm_acquire!(host)
                        got = true
                        break
                    end
                    sleep(0.1)
                end
                if !got && isfile(log_path)
                    @warn "Worker smoke test timed out" worker_log = read(log_path, String)
                end
                @test got
                if got
                    sc = Strata.shm_reader_scalars(host)
                    @test sc[16] == 1.0
                    @test Int32(round(sc[1])) == WORKER_TASK_RECON_GSR
                    @test sc[4] < 1.0e-6
                end
            finally
                Strata.shm_send_cmd!(host, Strata.ShmCommand(Strata.SHM_CMD_SHUTDOWN))
                sleep(0.2)
                Strata.shm_close!(host)
            end
        end
    end
end
