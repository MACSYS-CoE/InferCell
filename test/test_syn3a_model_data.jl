using Test
using InferCell

# KIM-232: the full syn3A model's exported tables, vendored byte for byte from
# syn3a-ensemble's data/model/ at 2075809 (src/organisms/syn3a/data/README.md). This checks
# every file against the committed SHA256SUMS, and that SHA256SUMS lists every file. Base
# only: the hashes come from coreutils' `sha256sum`, which CI's ubuntu runners have.

const SYN3A_MODEL_DIR = joinpath(pkgdir(InferCell), "src", "organisms", "syn3a", "data",
                                 "model")
const SYN3A_MODEL_SUMS = joinpath(SYN3A_MODEL_DIR, "SHA256SUMS")

# `sha256sum` text-mode lines: 64 hex digits, two spaces, the path relative to model/.
function read_syn3a_model_sums(path = SYN3A_MODEL_SUMS)
    sums = Pair{String, String}[]
    for line in readlines(path)
        isempty(line) && continue
        m = match(r"^([0-9a-f]{64})  (\S.*)$", line)
        m === nothing && error("malformed SHA256SUMS line: $(repr(line))")
        push!(sums, String(m[2]) => String(m[1]))
    end
    return sums
end

sha256_of(path) = first(split(read(`sha256sum $path`, String)))

function syn3a_model_files_on_disk(dir = SYN3A_MODEL_DIR)
    files = String[]
    for (root, _, names) in walkdir(dir), name in names
        rel = relpath(joinpath(root, name), dir)
        rel == "SHA256SUMS" || push!(files, join(splitpath(rel), '/'))
    end
    return sort!(files)
end

@testset "syn3A full-model tables (KIM-232)" begin
    sums = read_syn3a_model_sums()
    listed = first.(sums)

    @testset "SHA256SUMS lists the 20 files on disk, and nothing else" begin
        @test length(sums) == 20
        @test allunique(listed)
        @test sort(listed) == syn3a_model_files_on_disk()
    end

    @testset "Every file matches its SHA-256" begin
        for (rel, expected) in sums
            @test sha256_of(joinpath(SYN3A_MODEL_DIR, rel)) == expected
        end
    end
end
