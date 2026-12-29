# Part of the 32-bit split of identifiable_functions.jl, see test_groups.toml.
@info "32-bit group: Sys.WORD_SIZE = $(Sys.WORD_SIZE), Sys.ARCH = $(Sys.ARCH)"
ENV["IDENTIFIABLE_FUNCTIONS_UNITS"] = "rest,-14,-19,-50"
try
    include(joinpath(@__DIR__, "..", "identifiable_functions.jl"))
finally
    delete!(ENV, "IDENTIFIABLE_FUNCTIONS_UNITS")
end
