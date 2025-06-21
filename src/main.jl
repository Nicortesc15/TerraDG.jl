using TerraDG


configfile = "./advection.yaml" , "./acoustic.yaml" , "./sibson.yaml" , "euler_gaussian.yaml" , "euler_sodshock_tube.yaml"
TerraDG.main(configfile)
