using MagnetostaticsWorker
using Strata
using Test

function _send_task!(host::Strata.ShmBridge, task_id::Int32; grid_n::Int64 = Int64(10))
    Strata.shm_send_cmd!(
        host, Strata.ShmCommand(
            Strata.SHM_CMD_SET_PARAM; param_id = WPARAM_TASK, arg_i64 = Int64(task_id),
        )
    )
    Strata.shm_send_cmd!(
        host, Strata.ShmCommand(
            Strata.SHM_CMD_SET_PARAM; param_id = WPARAM_GRID_N, arg_i64 = grid_n,
        )
    )
    Strata.shm_send_cmd!(
        host, Strata.ShmCommand(
            Strata.SHM_CMD_SET_PARAM; param_id = WPARAM_NOISE, arg_f64 = 0.0,
        )
    )
    Strata.shm_send_cmd!(
        host, Strata.ShmCommand(
            Strata.SHM_CMD_ACTION; arg_i64 = WACT_SOLVE,
        )
    )
    return nothing
end

@testset "MagnetostaticsWorker" begin
    @testset "All 7 solvers via in-memory ShmBridge" begin
        host, worker = Strata.shm_create_inmemory(mg_shm_spec())
        st = WorkerEngineState()
        for tid in Int32(1):Int32(7)
            _send_task!(host, tid; grid_n = Int64(10))
            if tid == WORKER_TASK_RECON_GSR
                did = @test_nowarn worker_handle_step!(st, worker)
                @test did
            else
                @test worker_handle_step!(st, worker)
            end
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

    @testset "Command staging, shutdown guard, and task view metadata" begin
        host, worker = Strata.shm_create_inmemory(mg_shm_spec())
        st = WorkerEngineState()

        # Solve followed by shutdown in same step must not launch solve
        _send_task!(host, WORKER_TASK_FFT; grid_n = Int64(10))
        Strata.shm_send_cmd!(host, Strata.ShmCommand(Strata.SHM_CMD_SHUTDOWN))
        @test !worker_handle_step!(st, worker)
        @test !st.running
        @test st.solve_count == Int64(0)

        # Partial SET_PARAM without WACT_SOLVE must not mutate active task_id
        st2 = WorkerEngineState()
        _send_task!(host, WORKER_TASK_RECON_GSR; grid_n = Int64(10))
        Strata.shm_send_cmd!(
            host, Strata.ShmCommand(
                Strata.SHM_CMD_SET_PARAM;
                param_id = WPARAM_VIEW_MODE,
                arg_i64 = Int64(WORKER_VIEW_SIGMA),
            )
        )
        # Trailing partial task change with no WACT_SOLVE
        Strata.shm_send_cmd!(
            host, Strata.ShmCommand(
                Strata.SHM_CMD_SET_PARAM;
                param_id = WPARAM_TASK,
                arg_i64 = Int64(WORKER_TASK_FFT),
            )
        )
        @test worker_handle_step!(st2, worker)
        @test st2.task_id == WORKER_TASK_RECON_GSR
        @test Strata.shm_acquire!(host)
        @test Strata.shm_reader_table_cell(host, 5, 1) == "Max |A|"
        @test Strata.shm_reader_table_cell(host, 5, 3) == "T·m"
        @test Strata.shm_reader_table_cell(host, 8, 2) == "Reconstructed |B|"

        # GSR flux view publishes Max |A| and Flux |A| with zero WSCAL_MAX_SIGMA
        Strata.shm_send_cmd!(
            host, Strata.ShmCommand(
                Strata.SHM_CMD_SET_PARAM;
                param_id = WPARAM_TASK,
                arg_i64 = Int64(WORKER_TASK_RECON_GSR),
            )
        )
        Strata.shm_send_cmd!(
            host, Strata.ShmCommand(
                Strata.SHM_CMD_SET_PARAM;
                param_id = WPARAM_VIEW_MODE,
                arg_i64 = Int64(WORKER_VIEW_SIGMA),
            )
        )
        Strata.shm_send_cmd!(
            host, Strata.ShmCommand(
                Strata.SHM_CMD_ACTION; arg_i64 = WACT_SOLVE,
            )
        )
        @test worker_handle_step!(st2, worker)
        @test Strata.shm_acquire!(host)
        sc_gsr = Strata.shm_reader_scalars(host)
        @test sc_gsr[6] == 0.0
        @test Strata.shm_reader_table_cell(host, 8, 2) == "Flux |A|"

        # FFT normalizes unsupported uncertainty view to WORKER_VIEW_RECON
        Strata.shm_send_cmd!(
            host, Strata.ShmCommand(
                Strata.SHM_CMD_SET_PARAM;
                param_id = WPARAM_TASK,
                arg_i64 = Int64(WORKER_TASK_FFT),
            )
        )
        Strata.shm_send_cmd!(
            host, Strata.ShmCommand(
                Strata.SHM_CMD_SET_PARAM;
                param_id = WPARAM_VIEW_MODE,
                arg_i64 = Int64(WORKER_VIEW_SIGMA),
            )
        )
        Strata.shm_send_cmd!(
            host, Strata.ShmCommand(
                Strata.SHM_CMD_ACTION; arg_i64 = WACT_SOLVE,
            )
        )
        @test worker_handle_step!(st2, worker)
        @test Strata.shm_acquire!(host)
        sc_fft = Strata.shm_reader_scalars(host)
        @test Int32(round(sc_fft[13])) == WORKER_VIEW_RECON
        @test isempty(Strata.shm_reader_table_cell(host, 5, 1))

        # Conducting sphere reports interior residual and Max |B_ind|
        _send_task!(host, WORKER_TASK_CONDUCTING_SPHERE; grid_n = Int64(10))
        @test worker_handle_step!(st2, worker)
        @test Strata.shm_acquire!(host)
        @test Strata.shm_reader_table_cell(host, 3, 1) == "Int RMS"
        @test Strata.shm_reader_table_cell(host, 5, 1) == "Max |B_ind|"

        # Conducting cylinder reports wall flux residual and dominant τ₁
        _send_task!(host, WORKER_TASK_CONDUCTING_CYLINDER; grid_n = Int64(10))
        @test worker_handle_step!(st2, worker)
        @test Strata.shm_acquire!(host)
        @test Strata.shm_reader_table_cell(host, 7, 1) == "τ₁"
        @test Strata.shm_reader_table_cell(host, 7, 3) == "ms"

        Strata.shm_close!(worker)
        Strata.shm_close!(host)
    end

    @testset "Cross-process OS ShmBridge smoke" begin
        mktempdir() do tmp
            shm_name = "/mgt_" * string(getpid()) * "_" *
                string(time_ns() & 0x0fff, base = 16)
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
