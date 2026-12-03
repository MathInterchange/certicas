# Narrow extension of the pinned input adapter. Parse the original spelling so
# that overloaded functions and formal derivative orders survive translation.
const SPECIAL_HEADS = Dict(
    (:erfi, 1) => "Erfi", (:FresnelC, 1) => "FresnelC",
    (:Ei, 1) => "ExpIntegralEi", (:Ei, 2) => "ExpIntegralE",
    (:Si, 1) => "SinIntegral", (:Ci, 1) => "CosIntegral",
    (:Shi, 1) => "SinhIntegral", (:Chi, 1) => "CoshIntegral",
    (:polylog, 2) => "PolyLog", (:LambertW, 1) => "LambertW",
    (:f, 1) => "f", (:g, 1) => "g",
)
array(head, args) = "[" * join([jsonstr(head); args], ",") * "]"

function extended_mathjson(ex)
    if ex isa Integer || ex isa AbstractFloat
        return mathjson(ex)
    elseif ex isa Symbol
        return mathjson(get(Dict(:Pi => :pi, :I => :im), ex, ex))
    end
    ex isa Expr && ex.head === :call || error("Unsupported input node")
    op, args = first(ex.args), ex.args[2:end]
    if op isa Expr && Meta.isexpr(op, :call, 2)
        d, f = op.args
        if Meta.isexpr(d, :call, 2) && d.args[1] === :Derivative && f in (:f, :g) && length(args) == 1
            # A formal operator on a unary function, including negative and
            # symbolic orders. Keep the application and its argument together.
            return array("FormalDerivativeAt", [extended_mathjson(d.args[2]),
                array(String(f), [extended_mathjson(only(args))])])
        end
    end
    op isa Symbol || error("Unsupported operator application")
    n = length(args)
    if op === :Zeta && n == 3 && args[1] === 0
        return array("HurwitzZeta", extended_mathjson.(args[2:3]))
    end
    head = get(SPECIAL_HEADS, (op,n), nothing)
    if head === nothing
        head = if op === :+ && n >= 2
            "Add"
        elseif op === :* && n >= 2
            "Multiply"
        elseif op === :- && n in (1,2)
            n == 1 ? "Negate" : "Subtract"
        elseif op === :/ && n == 2
            "Divide"
        elseif op === :^ && n == 2
            "Power"
        elseif n == 1
            get(CE_FUNCS, Symbol(get(Mapleish.JULIA, String(op), String(op))), nothing)
        end
    end
    head === nothing && error("Unsupported function or arity: $op/$n")
    return array(head, extended_mathjson.(args))
end
