
"""
Return the `y_true` and `y_pred` sampling points for a given constitutive model and experimental test.
"""
function experiment_prediction(model::PhysicalModel, data::MechanicalTest)
  y_true = data.measurement.σ
  y_pred = evaluate_stress(model, data.protocol, data.condition, data.geometry)
  return y_true, y_pred
end

function experiment_prediction(model::PhysicalModel, data::ThermalTest)
  y_true = data.measurement.cv
  y_pred = evaluate_cv(model, data.protocol, data.condition, data.geometry)
  return y_true, y_pred
end

function experiment_prediction(model::PhysicalModel, data::ThermoDielectricTest)
  y_true = data.measurement.ε
  y_pred = evaluate_epsilon(model, data.protocol, data.condition, data.geometry)
  return y_true, y_pred
end

function experiment_prediction(model::PhysicalModel, data::DynamicMechanicalTest)
  y_true = data.measurement.G
  y_pred = evaluate_storage_modulus(model, data.protocol, data.condition, data.geometry)
  return y_true, y_pred
end

function experiment_prediction(model::PhysicalModel, data::Vector{<:ExperimentData})
  y = map(d -> experiment_prediction(model, d), data)
  return vcat(first.(y)...), vcat(last.(y)...)
end

"""
Return the value that makes the residuals of an experiment dimensionless: the maximum absolute measurement,
or each measured value for a [`DynamicMechanicalTest`](@ref), because the modulus can span several decades.
"""
normalization(::ExperimentData, y_true) = maximum(abs, y_true)

normalization(::DynamicMechanicalTest, y_true) = y_true

"""
    normalized_residuals(model, data)
    normalized_residuals(model_builder, params, data)

Return the vector of normalized and weighted residuals for one/multiple experimental tests.
The sum of its squares is [`normalized_mse`](@ref), hence it is the input for a least-squares solver.
"""
function normalized_residuals(model::PhysicalModel, data::ExperimentData)
  y_true, y_pred = experiment_prediction(model, data)
  return sqrt(data.weight / length(y_true)) .* (y_pred .- y_true) ./ normalization(data, y_true)
end

function normalized_residuals(model::PhysicalModel, data::Vector{<:ExperimentData})
  total_weight = sum(d.weight for d in data)
  return reduce(vcat, [normalized_residuals(model, d) for d in data]) ./ sqrt(total_weight)
end

function normalized_residuals(model_builder, params, data)
  model = model_builder(params...)
  normalized_residuals(model, data)
end

"""
Normalized mean squared error (MSE) loss function.
Compute the loss function for a given constitutive model and one/multiple experimental tests
as the weighted normalized squared difference between the predicted and the measured values.
See [`normalization`](@ref HyperCalibration.normalization) for the reference value of each type of test.
"""
function normalized_mse(model::PhysicalModel, data::ExperimentData)
  y_true, y_pred = experiment_prediction(model, data)
  s2 = sum(abs2, (y_true .- y_pred) ./ normalization(data, y_true))
  return data.weight * s2 / length(y_true)
end

function normalized_mse(model::PhysicalModel, data::Vector{<:ExperimentData})
  sum(normalized_mse(model, d) for d in data) / sum(d.weight for d in data)
end

function normalized_mse(model_builder, params, data)
  model = model_builder(params...)
  normalized_mse(model, data)
end
