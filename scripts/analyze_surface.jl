using ClarkYIcing, DelimitedFiles, TOML
root = dirname(@__DIR__)
report = Dict{String,Any}()
conditions = TOML.parsefile(joinpath(root, "results", "pilot_conditions.toml"))
for name in get(conditions, "case_names", ["clean", "leading", "front", "middle"])
    path = joinpath(root, "results", "surface_$(name).csv")
    isfile(path) || continue
    values = readdlm(path, ',', Float64; skipstart=1)
    f = pressure_force(values[:, 1], values[:, 2], values[:, 3])
    alpha = isempty(ARGS) ? conditions["alpha_deg"] : parse(Float64, first(ARGS))
    r = lift_drag(f.fx, f.fy, alpha)
    report[name] = Dict("fx_pressure"=>f.fx, "fy_pressure"=>f.fy,
                        "cl_pressure"=>r.cl, "cd_pressure"=>r.cd, "alpha_deg"=>alpha)
end
open(joinpath(root, "results", "julia_pressure_check.toml"), "w") do io
    TOML.print(io, report; sorted=true)
end
println("Julia pressure integration: ", report)
