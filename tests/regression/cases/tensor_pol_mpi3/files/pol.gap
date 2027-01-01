gap_beg tensor_readout
target = polarisability
rcut = 3.0
n_channels = 3
cross_channels = 2
species_pairs = .true.
use_soap = .true.
use_2b = .false.
use_3b = .false.
use_bond = .true.
bond_channels = 2
bond_l_max = 2
gap_end

gap_beg soap_turbo
n_species = 2
species = C O
central_species = 1
rcut = 3.5 3.5
buffer = 0.5 0.5
atom_sigma_r = 0.5 0.5
atom_sigma_t = 0.5 0.5
atom_sigma_r_scaling = 0. 0.
atom_sigma_t_scaling = 0. 0.
amplitude_scaling = 1. 1.
n_max = 2 2
l_max = 2
nf = 4. 4.
central_weight = 1. 1.
scaling_mode = polynomial
basis = "poly3"
radial_enhancement = 0
zeta = 2
delta = 0.7
n_columns = 22
desc_sparse = 'Qs_1.dat'
alphas_sparse = 'alphas_pol_1.dat'
gap_end

gap_beg soap_turbo
n_species = 2
species = C O
central_species = 2
rcut = 3.5 3.5
buffer = 0.5 0.5
atom_sigma_r = 0.5 0.5
atom_sigma_t = 0.5 0.5
atom_sigma_r_scaling = 0. 0.
atom_sigma_t_scaling = 0. 0.
amplitude_scaling = 1. 1.
n_max = 2 2
l_max = 2
nf = 4. 4.
central_weight = 1. 1.
scaling_mode = polynomial
basis = "poly3"
radial_enhancement = 0
zeta = 2
delta = 0.7
n_columns = 22
desc_sparse = 'Qs_2.dat'
alphas_sparse = 'alphas_pol_2.dat'
gap_end

gap_beg site_bond
bond_type = 1
rcut = 4.5
n_bond = 24
zeta = 2
delta = 0.3
n_columns = 2
desc_sparse = 'bond_pol_1.dat'
alphas_sparse = 'bond_alphas_pol_1.dat'
gap_end

gap_beg site_bond
bond_type = 2
rcut = 4.5
n_bond = 24
zeta = 2
delta = 0.3
n_columns = 2
desc_sparse = 'bond_pol_2.dat'
alphas_sparse = 'bond_alphas_pol_2.dat'
gap_end

gap_beg site_bond
bond_type = 3
rcut = 4.5
n_bond = 24
zeta = 2
delta = 0.3
n_columns = 2
desc_sparse = 'bond_pol_3.dat'
alphas_sparse = 'bond_alphas_pol_3.dat'
gap_end

gap_beg site_bond
bond_type = 4
rcut = 4.5
n_bond = 24
zeta = 2
delta = 0.3
n_columns = 2
desc_sparse = 'bond_pol_4.dat'
alphas_sparse = 'bond_alphas_pol_4.dat'
gap_end

