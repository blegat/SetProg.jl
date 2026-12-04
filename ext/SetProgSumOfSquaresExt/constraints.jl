function SumOfSquares.moment_matrix(cref::SetProg.SetConstraintRef)
    return SumOfSquares.moment_matrix(SetProg.transformed_constraint(cref))
end
