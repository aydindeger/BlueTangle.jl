using Documenter
using BlueTangle

makedocs(
    root = @__DIR__,
    sitename = "BlueTangle.jl",
    authors="Aydin Deger",
    format = Documenter.HTML(
        edit_link = "main",
        prettyurls = get(ENV, "CI", nothing) == "true"
    ),
    pages = [
        "Home" => "index.md",
        "Examples" => "examples.md",
        "Backends" => "backends.md",
        "Quantum Machine Learning" => "qml.md",
        "Quantum Error Correction" => [
            "Overview and encoded algorithms" => "qec.md",
            "Noisy fault-tolerant gadgets" => "fault_tolerance.md",
            "Codes, distances, and magic-state factories" => "magic_factory.md"
        ],
        "OpenQASM" => "qasm.md",
        "Functions" => "functions.md"
    ]
)

deploydocs(
    repo = "github.com/aydindeger/BlueTangle.jl.git",
    devbranch = "main",
    branch = "gh-pages",
    versions = nothing
)
