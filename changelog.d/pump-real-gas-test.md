### Added — test for the compressor and vacuum pump on a real gas
- Unit test `PumpRealGas`: with a Peng–Robinson EOS, `SuctionCompressibility` equals the cubic's Z at the suction state, and the power and the molar flow of the compressor and the vacuum pump scale with Z1 against the ideal-gas result. Z1 = 1 without a cubic.
