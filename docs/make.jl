using Documenter, Ebtelia

makedocs(
    sitename = "Ebtelia",
    pages = ["Home" => "index.md", "Installation" => "install.md"],
)

deploydocs(
    repo = "github.com/USERNAME/REPO.git",
    devbranch = "main",
    versions = nothing,  # one copy of the site, no version folders
)