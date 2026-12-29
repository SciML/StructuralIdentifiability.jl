# Split off from Core32Files, see test_groups.toml.
@info "32-bit group: Sys.WORD_SIZE = $(Sys.WORD_SIZE), Sys.ARCH = $(Sys.ARCH)"
include(joinpath(@__DIR__, "..", "paradigm_shift.jl"))
