using Documenter, Ebtelia

ENV["GKSwstype"] = "100"

makedocs(
    sitename = "Ebtelia",
    pages = [
        "Home" => "index.md", 
        "Installation" => "install.md",
        "Examples" => [
            "examples/index.md",
            "examples/klimchuk2008.md",
            "examples/cargill2012.md",
            "examples/barnes2016.md",
            "examples/rajhans2022.md",
            "examples/cargill2022.md",
        ],
    ],
)

deploydocs(
    repo = "github.com/jwreep/Ebtelia.git",
    devbranch = "main",
    versions = nothing,  # one copy of the site, no version folders
)