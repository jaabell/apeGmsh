### Changed

- A multi-yield soil (PIMY, PDMY, PDMY02) under `algorithm Linear` is no longer refused when the chain's integrator is the fork's `LadrunoDynamicRelaxation`. Its `newStep()` updates the elements to the new trial strain before `Linear` forms the residual, so the stress it commits is current (checked at ladruño `303eaf008`). Plain static `Linear` and `CentralDifferenceLadruno` are still refused.
