using Documenter, Ebtelia

ENV["GKSwstype"] = "100"

makedocs(
    sitename = "Ebtelia",
    pages = [
        "Home" => "index.md", 
        "Installation" => "install.md",
        "Examples" => [
            "examples/index.md",
        ],
    ],
)

deploydocs(
    repo = "github.com/jwreep/Ebtelia.git",
    devbranch = "main",
    versions = nothing,  # one copy of the site, no version folders
)