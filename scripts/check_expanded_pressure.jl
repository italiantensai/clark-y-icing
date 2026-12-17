using ClarkYIcing, DelimitedFiles, TOML
root=dirname(@__DIR__)
report=Dict{String,Any}()
for name in ["clean","leading","front","middle","aft","near_trailing"]
    a=readdlm(joinpath(root,"results","surface_settled_$(name).csv"),',',Float64;skipstart=1)
    f=pressure_force(a[:,1],a[:,2],a[:,3])
    r=lift_drag(f.fx,f.fy,5.0)
    report[name]=Dict("cl_pressure"=>r.cl,"cd_pressure"=>r.cd)
end
open(joinpath(root,"results","2026-12-17","julia_pressure_check.toml"),"w") do io
    TOML.print(io,report;sorted=true)
end
println("Six-section independent pressure integration completed")
