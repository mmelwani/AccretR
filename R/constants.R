# Invariant physical constants:
Earth_mass_kg <- 5.972e+24
Earth_radius_m <- 6371e+3
G <- 6.67408e-11
H2O_LHV <- 2260e+3 # J/kg Latent heat of vaporization of water (Datt et al., 2014)
H2O_LHF <- 334e+3 # J/kg Latent heat of fusion of water (Datt et al., 2014)
H2O_Cp <- 4184 # J/Kg/K Specific heat capacity of water
H2O_T_melt <- 273.15 # K Melting temperature of water ice
H2O_T_vap <- 2214/(8.771 - log10(750.062)) # K (375.5) Temperature at which the vapor pressure of water is 1 bar (750.062 mmHg), from Lunine and Stevenson (1982), Equation 23. The pressure of 1 bar is an assumption, because AccretR does not model an atmosphere.
H_molar_mass <- 1.00794 # g/mol
O_molar_mass <- 15.999 # g/mol
H2O_molar_mass <- 2*H_molar_mass + O_molar_mass
