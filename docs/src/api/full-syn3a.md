```@meta
CurrentModule = InferCell
```

# The full syn3A model

Source: [`src/organisms/syn3a/api.jl`](https://github.com/MACSYS-CoE/InferCell/blob/main/src/organisms/syn3a/api.jl), [`src/organisms/syn3a/engine/cell.jl`](https://github.com/MACSYS-CoE/InferCell/blob/main/src/organisms/syn3a/engine/cell.jl).

[`predict`](@ref) takes the model object too, on its [own page](predict.md). The
[user guide](../user-guide/full-syn3a.md) has a quick start.

`simulate` has two methods. With `design`, it returns a dataset. With the whole vector of
838 multipliers and one `seed`, it runs one cell and returns the engine's record.

```@docs
syn3a_model
syn3a_param_names
Syn3ARun
```

```@autodocs
Modules = [InferCell]
Pages = ["organisms/syn3a/api.jl"]
```

```@docs
simulate(::Syn3AModel, ::AbstractVector{<:Real})
```
