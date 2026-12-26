using LinearAlgebra
using MagnetostaticsCore
using MagnetostaticsGUI
using StaticArrays
using Strata
using Test

@testset "MagnetostaticsGUI" begin
    @testset "Headless CLI and screenshots" begin
        @test run_gui(; args = ["--cpu", "--headless", "--frames=3"]) == Cint(0)
        mktempdir() do tmp
            p1 = joinpath(tmp, "helmholtz.png")
            @test render_screenshot(p1; preset_id = Int32(1))
            @test isfile(p1) && filesize(p1) > 1000
            @test open(io -> read(io, 4), p1) == UInt8[0x89, 0x50, 0x4e, 0x47]

            p2 = joinpath(tmp, "flare_no_slice.png")
            @test render_screenshot(
                p2; preset_id = Int32(5), sidebar_tab = Int32(4), show_slice = false,
            )
            @test isfile(p2) && filesize(p2) > 1000
        end
    end

    @testset "Physics and topology diagnostics" begin
        app_h = AppState(; preset_id = Int32(1))
        @test app_h.metrics.uniformity_pct < 2.0
        @test app_h.metrics.b_center_t > 0.0

        app_a = AppState(; preset_id = Int32(2))
        @test any(np -> !np.is_poloidal && (np.kind === :A || np.kind === :B), app_a.nulls)

        app_m = AppState(; preset_id = Int32(3))
        @test app_m.metrics.mirror_ratio > 1.2
        @test 0.0 < app_m.metrics.loss_cone_deg < 90.0

        app_f = AppState(; preset_id = Int32(5))
        @test any(np -> np.is_poloidal && np.kind === :X_point, app_f.nulls)

        app_s = AppState(; preset_id = Int32(6))
        @test any(np -> np.is_poloidal && np.kind === :O_point, app_s.nulls)
        op = first(filter(np -> np.is_poloidal && np.kind === :O_point, app_s.nulls))
        @test abs(op.point.x - 1.8) < 1.0e-4

        for pid in Int32(1):Int32(length(PRESET_NAMES))
            app = AppState(; preset_id = pid)
            @test !isempty(app.lines)
            @test all(isfinite, app.slice.values)
        end
    end

    @testset "Zero-eval expression VM" begin
        for tmpl in MagnetostaticsGUI.EXPR_TEMPLATES
            ok, err, prog = compile_expr_program(tmpl)
            @test ok && isempty(err)
            b = eval_expr_b(prog, SA[0.2, -0.1, 0.3])
            @test all(isfinite, b)
        end
        ok_bad, err_bad, _ = compile_expr_program("Bx = sin(")
        @test !ok_bad && !isempty(err_bad)
    end

    @testset "Exports and project JSON roundtrip" begin
        mktempdir() do tmp
            app = AppState(; preset_id = Int32(5))
            vti_p = joinpath(tmp, "field.vti")
            vtk_p = joinpath(tmp, "field.vtk")
            vtp_p = joinpath(tmp, "lines.vtp")
            csv_p = joinpath(tmp, "cut.csv")
            jl_p = joinpath(tmp, "scene.jl")
            json_p = joinpath(tmp, "project.json")

            @test write_field_vti(vti_p, app.scene, (9, 9, 9))
            @test write_field_vtk(vtk_p, app.scene, (9, 9, 9))
            @test write_geometry_vtp(vtp_p, app.lines)
            @test write_cut_csv(csv_p, app.cut)
            @test write_julia_script(jl_p, app.scene)
            @test save_project_json(json_p, app.scene)

            @test filesize(vti_p) > 500
            @test filesize(vtk_p) > 500
            @test filesize(vtp_p) > 500
            @test filesize(csv_p) > 200
            @test occursin("FLARECoils", read(jl_p, String))

            scene2 = TopologyScene(; preset_id = Int32(1))
            ok, err = load_project_json(json_p, scene2)
            @test ok && isempty(err)
            @test scene2.preset_id == Int32(5)
            @test length(scene2.sources) == length(app.scene.sources)
            @test MagnetostaticsGUI.vnorm(
                eval_b(scene2, Vec3(0.75, 0.0, 0.1)) -
                eval_b(app.scene, Vec3(0.75, 0.0, 0.1))
            ) < 1.0e-12
        end
    end
end
