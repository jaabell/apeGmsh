### Changed

- A multi-yield soil (PIMY, PDMY, PDMY02) under `algorithm Linear` is no longer refused when the chain's integrator is the fork's `LadrunoDynamicRelaxation` or `CentralDifferenceLadruno`. Their `newStep()` updates the elements to the new trial strain before `Linear` forms the residual, so the stress they commit is current (checked at ladruño `303eaf008`). Plain static `Linear` is still refused.
