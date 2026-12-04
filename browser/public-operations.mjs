// The public surface of `compute`. This module has no imports, so the host
// side can validate requests without loading the kernel.
export const publicRelations = [
  "defined_and_equal",
  "taylor_expansion",
  "has_unilateral_laplace_transform",
  "has_unilateral_z_transform",
  "complete_solution_set",
  "reduced_groebner_basis_of_ideal",
];

// Commands exposed through `compute`, with the declared kinds each accepts for
// the variables it mentions. Some kernel methods ignore a declared domain, and
// the dispatcher then records the declaration unchanged. Integer and complex
// declarations are therefore accepted only where the method itself checks them.
export const publicCommands = {
  Series: ["real", "complex"],
  PartialFraction: ["real", "complex"],
  GroebnerBasis: ["real", "complex"],
  ZTransform: ["integer", "complex"],
  InverseZTransform: ["integer", "complex"],
  LaplaceTransform: ["real", "complex"],
  InverseLaplaceTransform: ["real", "complex"],
  Solve: ["real"],
  Limit: ["real"],
};
