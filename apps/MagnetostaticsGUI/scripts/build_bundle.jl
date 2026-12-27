using JuliaC
using TOML

const GUI_ROOT = normpath(joinpath(@__DIR__, ".."))
const REPO_ROOT = normpath(joinpath(GUI_ROOT, "..", ".."))
const CORE_PATH = replace(normpath(joinpath(REPO_ROOT, "lib", "MagnetostaticsCore")),
    "\\" => "/")
const APP_DISPLAY_NAME = "MagnetostaticsGUI"
const APP_BUNDLE_ID = "io.github.henry2004y.magnetostaticsgui"
const ICON_PNG_PATH = joinpath(GUI_ROOT, "assets", "icon.png")
const ICON_ICO_PATH = joinpath(GUI_ROOT, "assets", "icon.ico")

function _parse_args(args::Vector{String})
    output_dir = joinpath(GUI_ROOT, "build", "dist")
    exe_name = "magnetostatics-gui"
    cpu_target = VERSION >= v"1.13-" ? nothing : "generic"
    archive = false
    skip_smoke = false

    for arg in args
        if startswith(arg, "--output-dir=")
            output_dir = abspath(arg[14:end])
        elseif startswith(arg, "--name=")
            exe_name = arg[8:end]
        elseif startswith(arg, "--cpu-target=")
            cpu_target = arg[14:end]
        elseif arg == "--archive"
            archive = true
        elseif arg == "--skip-smoke"
            skip_smoke = true
        else
            error("Unknown option: $arg")
        end
    end

    return (; output_dir, exe_name, cpu_target, archive, skip_smoke)
end

function _platform_tag()::String
    os_tag = Sys.iswindows() ? "windows" : (Sys.isapple() ? "macos" : "linux")
    return "$(os_tag)-$(Sys.ARCH)"
end

function _stage_app_copy!(dst_dir::String)
    proj_src = joinpath(GUI_ROOT, "Project.toml")
    proj_dst = joinpath(dst_dir, "Project.toml")
    raw = read(proj_src, String)
    rewritten = replace(
        raw,
        "MagnetostaticsCore = {path = \"../../lib/MagnetostaticsCore\"}" =>
            "MagnetostaticsCore = {path = \"$(CORE_PATH)\"}",
    )
    parsed = TOML.parse(rewritten)
    haskey(parsed, "sources") || error("Expected [sources] in Project.toml")
    write(proj_dst, rewritten)
    cp(joinpath(GUI_ROOT, "src"), joinpath(dst_dir, "src"); force = true)
    open(joinpath(dst_dir, "LocalPreferences.toml"), "w") do io
        println(io, "[Strata]")
        println(io, "lib_source = \"system\"")
    end
    return nothing
end

function _probe_strata_assets()
    probe_expr = """
    using Pkg
    Pkg.instantiate(; io = devnull)
    using Strata
    println("STRATA_DIR=", pkgdir(Strata))
    println("SDL_PATH=", Strata.SDL2_jll.libsdl2_path)
    for d in Strata.SDL2_jll.LIBPATH_list
        println("LIB_DIR=", d)
    end
    """
    cmd = addenv(
        `$(Base.julia_cmd()) --startup-file=no --project=$GUI_ROOT -e $probe_expr`,
        "JULIA_LOAD_PATH" => nothing,
    )
    out = read(cmd, String)
    strata_dir = ""
    sdl_path = ""
    lib_dirs = String[]
    for raw in eachline(IOBuffer(out))
        line = strip(raw)
        if startswith(line, "STRATA_DIR=")
            strata_dir = String(line[12:end])
        elseif startswith(line, "SDL_PATH=")
            sdl_path = String(line[10:end])
        elseif startswith(line, "LIB_DIR=")
            d = String(line[9:end])
            isempty(d) || (d in lib_dirs) || push!(lib_dirs, d)
        end
    end
    isdir(strata_dir) || error("Could not locate Strata package directory")
    return (; strata_dir, sdl_path, lib_dirs)
end

function _bake_strata_atlas!(bundle_dir::String, strata_dir::String)
    fonts_src = joinpath(strata_dir, "assets", "fonts")
    reg_ttf = joinpath(fonts_src, "DejaVuSans.ttf")
    mono_ttf = joinpath(fonts_src, "DejaVuSansMono.ttf")
    isfile(reg_ttf) || error("Missing bundled DejaVuSans.ttf in $fonts_src")
    fonts_dst = joinpath(bundle_dir, "assets", "fonts")
    mkpath(fonts_dst)
    out_atlas = joinpath(fonts_dst, "strata_atlas.mgfa")
    bake_expr = """
    using Strata
    using MagnetostaticsGUI
    reg = $(repr(reg_ttf))
    mono = $(repr(mono_ttf))
    out = $(repr(out_atlas))
    meta, pixels = Strata.bake_atlas(
        reg, 40, MagnetostaticsGUI.PHYSICS_EXTRA_CHARSET;
        atlas_size = 1536,
        mono_path = isfile(mono) ? mono : "",
        bold_path = "",
        fallback_path = reg,
    )
    MagnetostaticsGUI.write_baked_atlas(out, meta, pixels)
    println("BAKED_BYTES=", filesize(out))
    """
    cmd = addenv(
        `$(Base.julia_cmd()) --startup-file=no --project=$GUI_ROOT -e $bake_expr`,
        "JULIA_LOAD_PATH" => nothing,
    )
    run(cmd)
    isfile(out_atlas) || error("Failed to bake SDF font atlas: $out_atlas")
    lic_src = joinpath(fonts_src, "LICENSE")
    isfile(lic_src) && cp(lic_src, joinpath(fonts_dst, "LICENSE"); force = true)
    return nothing
end

function _stage_windows_jll_dlls!(
        bundle_dir::String, sdl_path::String, lib_dirs::Vector{String},
    )
    bin_dir = joinpath(bundle_dir, "bin")
    mkpath(bin_dir)
    julia_bin = normpath(Sys.BINDIR)
    isfile(sdl_path) || error("Missing JLL DLL: $sdl_path")
    cp(sdl_path, joinpath(bin_dir, basename(sdl_path)); force = true)
    for d in lib_dirs
        isdir(d) || continue
        normpath(d) == julia_bin && continue
        for fn in readdir(d)
            endswith(lowercase(fn), ".dll") || continue
            src = joinpath(d, fn)
            dst = joinpath(bin_dir, fn)
            isfile(src) && !isfile(dst) && cp(src, dst; force = true)
        end
    end
    return nothing
end

_macos_is_system_dylib(p::String)::Bool =
    startswith(p, "/System/") || startswith(p, "/usr/lib/")

function _macos_otool_deps(path::String)::Vector{String}
    out = read(`otool -L $path`, String)
    deps = String[]
    first_line = true
    for raw in eachline(IOBuffer(out))
        first_line && (first_line = false; continue)
        s = strip(raw)
        isempty(s) && continue
        idx = findfirst(" (", s)
        dep = idx === nothing ? String(s) : String(rstrip(s[1:prevind(s, first(idx))]))
        isempty(dep) || push!(deps, dep)
    end
    return deps
end

function _macos_resolve_dylib(
        dep::String, src_dir::String, search_dirs::Vector{String},
    )::String
    name = basename(dep)
    isempty(name) && return ""
    for d in search_dirs
        cand = joinpath(d, name)
        isfile(cand) && return cand
    end
    cand_local = joinpath(src_dir, name)
    isfile(cand_local) && return cand_local
    isabspath(dep) && isfile(dep) && return dep
    return ""
end

function _stage_macos_dylibs!(
        bundle_dir::String, sdl_path::String, lib_dirs::Vector{String},
    )
    lib_dir = joinpath(bundle_dir, "lib")
    mkpath(lib_dir)
    staged = Dict{String, String}()
    rewrites = Dict{String, Vector{Tuple{String, String}}}()
    queue = Tuple{String, String}[("libSDL2-2.0.0.dylib", sdl_path)]
    while !isempty(queue)
        target_name, src_path = popfirst!(queue)
        haskey(staged, target_name) && continue
        isfile(src_path) || error("macOS dylib not found for $target_name: $src_path")
        dst = joinpath(lib_dir, target_name)
        rm(dst; force = true)
        cp(src_path, dst; force = true, follow_symlinks = true)
        chmod(dst, 0o755)
        staged[target_name] = dst
        src_dir = dirname(src_path)
        item_rewrites = Tuple{String, String}[]
        for dep in _macos_otool_deps(src_path)
            _macos_is_system_dylib(dep) && continue
            dep_name = basename(dep)
            (isempty(dep_name) || dep_name == target_name) && continue
            dep_src = _macos_resolve_dylib(dep, src_dir, lib_dirs)
            isempty(dep_src) && continue
            same_file = try
                realpath(dep_src) == realpath(src_path)
            catch
                false
            end
            same_file && continue
            haskey(staged, dep_name) || push!(queue, (dep_name, dep_src))
            new_dep = "@loader_path/" * dep_name
            if dep != new_dep && !any(p -> p[1] == dep, item_rewrites)
                push!(item_rewrites, (dep, new_dep))
            end
        end
        rewrites[target_name] = item_rewrites
    end
    for target_name in sort!(collect(keys(staged)))
        dst = staged[target_name]
        args = String["-id", "@rpath/" * target_name]
        for (old_p, new_p) in get(rewrites, target_name, Tuple{String, String}[])
            push!(args, "-change", old_p, new_p)
        end
        push!(args, dst)
        run(`install_name_tool $args`)
        run(`codesign --force --sign - $dst`)
    end
    return nothing
end

function _package_version()::String
    parsed = TOML.parsefile(joinpath(GUI_ROOT, "Project.toml"))
    return string(get(parsed, "version", "0.1.0"))
end

function _write_bundle_readme!(bundle_dir::String, exe_name::String)
    open(joinpath(bundle_dir, "README.txt"), "w") do io
        println(io, "MagnetostaticsGUI standalone bundle")
        println(io, "Launch $(exe_name) (GUI) or pass --headless --frames=5.")
        println(io, "MCP Agent Bridge: pass --mcp (default http://127.0.0.1:47322/mcp).")
    end
    return nothing
end

function _write_linux_launcher!(bundle_dir::String, exe_name::String)
    path = joinpath(bundle_dir, APP_DISPLAY_NAME)
    open(path, "w") do io
        println(io, "#!/usr/bin/env bash")
        println(io, "set -euo pipefail")
        println(io, "DIR=\"\$(cd \"\$(dirname \"\${BASH_SOURCE[0]}\")\" && pwd)\"")
        println(io, "exec \"\${DIR}/bin/$(exe_name)\" \"\$@\"")
    end
    chmod(path, 0o755)
    if isfile(ICON_PNG_PATH)
        dst = joinpath(bundle_dir, "assets", "icon.png")
        mkpath(dirname(dst))
        cp(ICON_PNG_PATH, dst; force = true)
    end
    return nothing
end

function _write_macos_info_plist!(bundle_root::String, exe_name::String, version::String)
    plist = """
    <?xml version="1.0" encoding="UTF-8"?>
    <!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN"
      "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
    <plist version="1.0"><dict>
      <key>CFBundleDisplayName</key><string>$(APP_DISPLAY_NAME)</string>
      <key>CFBundleExecutable</key><string>$(exe_name)</string>
      <key>CFBundleIdentifier</key><string>$(APP_BUNDLE_ID)</string>
      <key>CFBundleName</key><string>$(APP_DISPLAY_NAME)</string>
      <key>CFBundlePackageType</key><string>APPL</string>
      <key>CFBundleShortVersionString</key><string>$(version)</string>
      <key>CFBundleVersion</key><string>$(version)</string>
      <key>NSHighResolutionCapable</key><true/>
    </dict></plist>
    """
    write(joinpath(bundle_root, "Info.plist"), plist)
    return nothing
end

function _isolated_path()::String
    if Sys.iswindows()
        win_dir = get(ENV, "SystemRoot", "C:\\Windows")
        return joinpath(win_dir, "System32") * ";" * win_dir
    end
    return "/usr/bin:/bin"
end

function _smoke_test_executable(exe_path::String, iso_path::String, tag::String)
    isfile(exe_path) || error("Smoke target missing ($tag): $exe_path")
    mktempdir() do tmp
        shot = joinpath(tmp, "smoke.png")
        cmd_h = addenv(
            `$exe_path --cpu --headless --frames=3`,
            "PATH" => iso_path,
            "JULIA_DEPOT_PATH" => tmp,
        )
        run(cmd_h)
        cmd_s = addenv(
            `$exe_path --cpu --headless --screenshot=$shot`,
            "PATH" => iso_path,
            "JULIA_DEPOT_PATH" => tmp,
        )
        run(cmd_s)
        isfile(shot) && filesize(shot) > 1000 ||
            error("Smoke screenshot failed ($tag): $shot")
        hdr = open(io -> read(io, 4), shot)
        hdr == UInt8[0x89, 0x50, 0x4e, 0x47] || error("Invalid PNG header ($tag)")
        println("Smoke passed [$tag] ($(filesize(shot)) bytes).")
    end
    return nothing
end

function _run_smoke_tests(bundle_dir::String, exe_name::String)
    iso = _isolated_path()
    if Sys.isapple()
        exe = joinpath(bundle_dir, "$(APP_DISPLAY_NAME).app", "Contents", "MacOS", exe_name)
        _smoke_test_executable(exe, iso, "app-bundle")
    elseif Sys.iswindows()
        bin_exe = joinpath(bundle_dir, "bin", "$(exe_name).exe")
        _smoke_test_executable(bin_exe, iso, "bin")
    else
        bin_exe = joinpath(bundle_dir, "bin", exe_name)
        top_exe = joinpath(bundle_dir, APP_DISPLAY_NAME)
        _smoke_test_executable(bin_exe, iso, "bin")
        _smoke_test_executable(top_exe, iso, "launcher")
    end
    return nothing
end

function _create_archive(output_dir::String, bundle_name::String)::String
    bundle_dir = joinpath(output_dir, bundle_name)
    if Sys.iswindows()
        ap = joinpath(output_dir, "$(bundle_name).zip")
        rm(ap; force = true)
        esc_bd = replace(bundle_dir, "'" => "''")
        esc_ap = replace(ap, "'" => "''")
        ps = "Compress-Archive -Path '$esc_bd' -DestinationPath '$esc_ap' -Force"
        run(`powershell -NoProfile -Command $ps`)
        return ap
    elseif Sys.isapple()
        ap = joinpath(output_dir, "$(bundle_name).dmg")
        rm(ap; force = true)
        mktempdir() do stage
            src_app = joinpath(bundle_dir, "$(APP_DISPLAY_NAME).app")
            dst_app = joinpath(stage, "$(APP_DISPLAY_NAME).app")
            run(`cp -a $src_app $dst_app`)
            symlink("/Applications", joinpath(stage, "Applications"))
            run(Cmd([
                "hdiutil", "create", "-volname", APP_DISPLAY_NAME,
                "-srcfolder", stage, "-ov", "-format", "UDZO", ap,
            ]))
        end
        return ap
    else
        ap = joinpath(output_dir, "$(bundle_name).tar.gz")
        rm(ap; force = true)
        run(`tar -czf $ap -C $output_dir $bundle_name`)
        return ap
    end
end

function _bundle_runtime_only!(
        recipe::BundleRecipe; exe_subdir::Union{Nothing, String} = nothing,
    )
    bundle_dir = recipe.output_dir::String
    mkpath(bundle_dir)
    image_recipe = recipe.link_recipe.image_recipe
    pc = JuliaC.PackageCompiler
    ctx2 = pc.create_pkg_context(image_recipe.instantiated_project)
    stdlibs = unique(
        vcat(
            pc.gather_stdlibs_project(ctx2),
            intersect(pc._STDLIBS, map(x -> x.name, Base._sysimage_modules)),
        )
    )
    libs_info = JuliaC._JULIA_DECLARES_RUNTIME_LIBRARIES ?
        JuliaC.bundle_libraries(recipe, stdlibs) :
        pc.bundle_julia_libraries(bundle_dir, stdlibs; quiet = image_recipe.quiet)
    pc.bundle_cert(bundle_dir)
    libdir = recipe.libdir
    src_julia_dir = joinpath(bundle_dir, "julia")
    dirs_to_remove = String[]
    if isdir(src_julia_dir)
        dest_root = joinpath(bundle_dir, libdir)
        mkpath(dest_root)
        dest_julia_dir = joinpath(dest_root, "julia")
        if abspath(src_julia_dir) != abspath(dest_julia_dir)
            isdir(dest_julia_dir) && push!(dirs_to_remove, dest_julia_dir)
            mv(src_julia_dir, dest_julia_dir; force = true)
        end
        if Sys.iswindows()
            for (root, _, files) in walkdir(dest_julia_dir)
                for f in files
                    endswith(f, ".dll") &&
                        cp(joinpath(root, f), joinpath(dest_root, f); force = true)
                end
            end
        end
    end
    outname = recipe.link_recipe.outname
    bindir = exe_subdir !== nothing ? exe_subdir : (Sys.iswindows() ? libdir : "bin")
    dest_dir = joinpath(bundle_dir, bindir)
    mkpath(dest_dir)
    dest = joinpath(dest_dir, basename(outname))
    if abspath(outname) != abspath(dest)
        mv(outname, dest; force = true)
        recipe.link_recipe.outname = dest
    end
    JuliaC.remove_unnecessary_libraries(recipe)
    JuliaC.is_privatize_enabled(recipe) && JuliaC.privatize_libjulia!(recipe)
    Sys.isapple() && JuliaC._codesign_bundle!(recipe)
    for dir in dirs_to_remove
        rm(dir; force = true, recursive = true)
    end
    image_recipe.quiet ||
        pc.print_bundle_info(libs_info, pc.BundledArtifacts(pc.BundledArtifactGroup[]))
    return nothing
end

function main(args::Vector{String})
    opts = _parse_args(args)
    bundle_name = "$(opts.exe_name)-$(_platform_tag())"
    bundle_dir = joinpath(opts.output_dir, bundle_name)
    rm(bundle_dir; recursive = true, force = true)
    mkpath(opts.output_dir)

    app_dir = Sys.isapple() ? joinpath(bundle_dir, "$(APP_DISPLAY_NAME).app") : ""
    bundle_root = Sys.isapple() ? joinpath(app_dir, "Contents") : bundle_dir
    exe_subdir = Sys.isapple() ? "MacOS" : nothing

    tmp_app = mktempdir()
    tmp_link = mktempdir()
    try
        _stage_app_copy!(tmp_app)
        img = ImageRecipe(;
            output_type = "--output-exe",
            file = tmp_app,
            trim_mode = "safe",
            add_ccallables = false,
            verbose = true,
            cpu_target = opts.cpu_target,
        )
        link = LinkRecipe(;
            image_recipe = img,
            outname = joinpath(tmp_link, opts.exe_name),
            rpath = "@bundle",
            ld_flags = String[],
        )
        bun = BundleRecipe(; link_recipe = link, output_dir = bundle_root)
        compile_products(img)
        link_products(link)
        _bundle_runtime_only!(bun; exe_subdir = exe_subdir)
    finally
        rm(tmp_app; recursive = true, force = true)
        rm(tmp_link; recursive = true, force = true)
    end

    assets = _probe_strata_assets()
    _bake_strata_atlas!(bundle_root, assets.strata_dir)
    if Sys.iswindows()
        _stage_windows_jll_dlls!(bundle_root, assets.sdl_path, assets.lib_dirs)
    elseif Sys.isapple()
        _stage_macos_dylibs!(bundle_root, assets.sdl_path, assets.lib_dirs)
    else
        _write_linux_launcher!(bundle_dir, opts.exe_name)
    end

    _write_bundle_readme!(bundle_dir, opts.exe_name)
    lic_src = joinpath(REPO_ROOT, "LICENSE")
    isfile(lic_src) && cp(lic_src, joinpath(bundle_dir, "LICENSE"); force = true)

    if Sys.isapple()
        res_dir = joinpath(bundle_root, "Resources")
        mkpath(res_dir)
        cp(
            joinpath(bundle_dir, "README.txt"),
            joinpath(res_dir, "README.txt");
            force = true,
        )
        isfile(lic_src) && cp(lic_src, joinpath(res_dir, "LICENSE"); force = true)
        _write_macos_info_plist!(bundle_root, opts.exe_name, _package_version())
        exe = joinpath(bundle_root, "MacOS", opts.exe_name)
        run(`codesign --force --deep --sign - $app_dir`)
        isfile(exe) || error("Missing macOS executable: $exe")
    end

    opts.skip_smoke || _run_smoke_tests(bundle_dir, opts.exe_name)
    if opts.archive
        ap = _create_archive(opts.output_dir, bundle_name)
        sz_mb = round(filesize(ap) / (1024 * 1024); digits = 2)
        println("Created archive: $ap ($(sz_mb) MiB)")
    else
        println("Created bundle: $bundle_dir")
    end
    return nothing
end

main(ARGS)
