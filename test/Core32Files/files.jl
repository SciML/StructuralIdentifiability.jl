# Every top-level test file except identifiable_functions.jl (split over the Core32Ident*
# groups) and paradigm_shift.jl (Core32Paradigm), so that together with those groups this
# is the file set that `Core` runs. See test_groups.toml.
@info "32-bit group: Sys.WORD_SIZE = $(Sys.WORD_SIZE), Sys.ARCH = $(Sys.ARCH)"
withenv("GROUP" => "Core") do
    for file in sort(readdir(joinpath(@__DIR__, "..")))
        endswith(file, ".jl") || continue
        file in ("runtests.jl", "identifiable_functions.jl", "paradigm_shift.jl") && continue
        include(joinpath(@__DIR__, "..", file))
    end
end
