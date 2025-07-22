if length(ARGS) != 1
    println(stderr, "Usage: julia --project=. src/main.jl <configuration.yaml>")
    exit(2)
end

using TerraDG

TerraDG.main(only(ARGS))
