import Test

verbose = true

include("runtests_elements.jl")
include("runtests_semiinfiniteelements.jl")
include("runtests_grid.jl")
include("runtests_solvers.jl")
include("runtests_solvers2.jl")
include("runtests_liftingline.jl")
include("runtests_liftingline_multisurface.jl")
include("runtests_liftingline_optimization.jl")
# include("runtests_liftingline_optimization_snopt.jl")

# if VERSION >= v"1.9" && !("remote" in Test.ARGS)
#     include("runtests_meshes.jl")
#     include("runtests_meshes2.jl")
# end
