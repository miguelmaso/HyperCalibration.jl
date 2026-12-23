using CSV

@testset "ExperimentsCSVExt" begin
  data = IOBuffer("id,freq,storage\n1,0.01,2e4\n2,0.1,5e4\n1,1.0,1e5\n")
  experiments = sort!(CSV.read(data, StorageModulusTest), by = d -> d.id)
  @test length(experiments) == 2
  @test experiments[1] isa StorageModulusTest
  @test frequencies(experiments[1]) == [0.01, 1.0]
  @test experiments[1].measurement.G == [2e4, 1e5]
  @test frequencies(experiments[2]) == [0.1]
end
