
@testset "ObjectiveFunctions" begin
  model = NeoHookean3D(λ=100.0, μ=10.0)
  protocol = QuasiStaticProtocol{Uniaxial}([1.0, 1.1, 1.2])
  predicted = evaluate_stress(model, protocol, StandardCondition(), PlateGeometry())

  data = UniaxialQuasiStaticTest(12, stretches(protocol), [0.0, 1.0, 2.0])
  observed, replayed = experiment_prediction(model, data)
  @test observed == data.measurement.σ
  @test replayed == predicted
  @test normalized_mse(model, data) ≥ 0
  @test normalized_mse(model, [data]) == normalized_mse(model, data)

  @testset "Storage modulus" begin
    model = GeneralizedMaxwell(NeoHookean3D(λ=0.0, μ=10.0), ViscousPolyconvex(μ=20.0, τ=2.0), ViscousPolyconvex(μ=50.0, τ=0.1))
    f = [0.01, 0.1, 1.0]  # Hz
    G = [10 + 20*(2π*x*2.0)^2/(1 + (2π*x*2.0)^2) + 50*(2π*x*0.1)^2/(1 + (2π*x*0.1)^2) for x in f]
    @test evaluate_storage_modulus(model, FrequencySweepProtocol(f), StandardCondition(), PlateGeometry()) ≈ G

    # The residual is relative to each value: a uniform error of 10 % gives a loss of 0.01, scaled by the weight
    dma = StorageModulusTest(1, f, G ./ 1.1, 3)
    @test normalized_mse(model, dma) ≈ 3 * 0.1^2
    @test r2_score(model, StorageModulusTest(f, G)) ≈ 1.0

    # Residuals and loss are consistent, also for a set with different types of tests
    λ = [1.0, 1.1, 1.2, 1.1, 1.0]
    dataset = ExperimentData[UniaxialCyclicLoadingTest(2, λ, 0.2, [0.0, 3.0, 5.0, 2.0, -1.0], 2.0), dma]
    @test sum(abs2, normalized_residuals(model, dma)) ≈ normalized_mse(model, dma)
    @test sum(abs2, normalized_residuals(model, dataset)) ≈ normalized_mse(model, dataset)
    @test normalized_mse(model, dataset) ≈ (normalized_mse(model, dataset[1]) + normalized_mse(model, dma)) / 5
  end
end
