using Documenter
using TerraDG

makedocs(
    modules = [TerraDG],
    sitename = "TerraDG Documentation",
    remotes = nothing,
    format = Documenter.HTML(edit_link = nothing, repolink = nothing)
)
