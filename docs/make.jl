using Documenter
using FLOWPanel
const pnl = FLOWPanel

include("src/generate_index.jl")
include("src/generate_examples.jl")

makedocs(
    sitename = "FLOWPanel.jl",
    format = Documenter.HTML(;
                                sidebar_sitename = false,
                                assets = ["assets/favicon.ico"],
                                collapselevel = 1
                            ),
    pages = [
                "Intro"             => "index.md",
                "Potential Flow"    => "potentialflow.md",
                "Elements"          => [
                                        "elements/paneldefinition.md",
                                        "Constant Source"  => "elements/constantsource.md",
                                        "Constant Doublet" => "elements/constantdoublet.md",
                                        "Semi-Infinite Doublet" => "elements/semiinfdoublet.md",
                                        "Non-Planar Semi-Infinite Doublet" => "elements/semiinfnonplanardoublet.md",
                                        "Constant Vortex Sheet" => "elements/constantvortexsheet.md",
                                       ],
                "Geometry Engine"   => [
                                        "Grid Generation" => [
                                                                "geometry/gridgeneration.md",
                                                                "geometry/gridgeneration-loft.md",
                                                                "geometry/gridgeneration-pathloft.md",
                                                                "geometry/gridgeneration-rev.md",
                                                                "geometry/gridgeneration-transf.md",
                                                                "geometry/gridgeneration-triang.md",
                                                            ]
                                        "Advanced" => [
                                                                "geometry/basics.md",
                                                                "geometry/basics-grid.md",
                                                                "geometry/basics-transformations.md",
                                                                "geometry/basics-loopedgrid.md",
                                                                "geometry/basics-surfacegrid.md",
                                                                "geometry/panel-gradient.md"
                                                            ]
                                      ],
                "Tutorials"        => [
                                        "Swept Wing" => [
                                                                "4.2° Angle of Attack" =>
                                                                            "examples/sweptwing-4p2aoa.md",
                                                                "examples/sweptwing-aoasweep.md",
                                                                "examples/sweptwing-solver.md"
                                                            ],
                                        "Centerbody" => [
                                                                "Source Elements" => "examples/centerbody-source.md",
                                                                "examples/centerbody-slice.md",
                                                                "examples/centerbody-vortexring.md"
                                                            ],
                                        "Duct" => [
                                                                "AOA Sweep" => "examples/duct-aoasweep.md",
                                                                "examples/duct-fluiddomain.md",
                                                                "examples/duct-leastsquares.md",
                                                            ],
                                        "Blended Wing Body" => [
                                                                "CAD Model" => "examples/blendedwingbody-cad.md",
                                                                "Unstructured Meshing" => "examples/blendedwingbody-gmsh.md",
                                                                "examples/blendedwingbody-TE.md",
                                                                "examples/blendedwingbody-aero.md",
                                                                "examples/blendedwingbody-gpucpu.md",
                                                            ],
                                        "Cessna 210" => [
                                                                "examples/cessna-openvsp.md",
                                                                "examples/cessna-TE.md",
                                                                "examples/cessna-aero.md",
                                                                "examples/cessna-vspgeom.md",
                                                            ],
                                        "Lifting Line" => [
                                                                "Weber Wing" => [
                                                                    "4.2° Angle of Attack" => 
                                                                        "examples/ll-weber-4p2aoa.md",
                                                                    "examples/ll-weber-aoasweep.md",
                                                                    "examples/ll-stabilityderivatives.md"
                                                                ],
                                                                "A50K27 Wing" => "examples/ll-a50k27.md",
                                                                "Coupled Wing and Tail" => "examples/ll-wingtail.md",
                                                                "Spanwise Regularization" => "examples/ll-regularization.md"
                                                            ],
                                       ],
                # "API Reference"     => ["api.md",
                #                         "api-elements.md",
                #                         "api-abstractbody.md"
                #                        ]
            ]
)



# Documenter can also automatically deploy documentation to gh-pages.
# See "Hosting Documentation" and deploydocs() in the Documenter manual
# for more information.
deploydocs(
    repo = "github.com/byuflowlab/FLOWPanel.jl.git",
    target = "build",
    deps = nothing,
    make = nothing,
    # devbranch = "master"
    # devbranch = "dev"
)
