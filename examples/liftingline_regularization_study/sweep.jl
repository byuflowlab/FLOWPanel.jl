include("common.jl")
wing, name, nel = ARGS[1], ARGS[2], parse(Int, ARGS[3])
w = build(wing, SCHEMES[name]; nel)
t0 = time(); rows = sweep(w)
write_rows("out/$(get(ENV, "MESH", "default") == "default" ? "" : "cos-")sweep-$wing-$name-n$nel.csv", rows)
post = filter(r -> abs(r.aoa) >= 12 && r.ok && r.okc, rows)
println("$wing $name n$nel: warm $(count(r->r.ok, rows))/$(length(rows)) cold $(count(r->r.okc, rows))/$(length(rows)) ",
        "max|dCL| post-stall $(round(maximum(abs(r.CLc - r.CL) for r in post), sigdigits=3)) ",
        "neg-eig $(count(r -> r.ok && r.eigmin < 0, rows)) warm-time $(round(sum(r.t for r in rows), digits=1)) s")
