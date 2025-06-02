program main
	use Tensor_type
	use Dimension_typede
	use datas
	use core
	use impurity_op
	use init
	!use ergo
	!use grad_op
	use sampling
	use energy_compute
	use correlation_compute
	use grad_op_mc
	use stochastic_reconf
	!use str_fac
	implicit none
	double precision :: r
	integer :: i
	!call Tin_init_extend()
	call Tin_init_extend_bond()
	!r=out_and_set_seed()
	 
	!call compute_correlation_read()
	!call compute_cor_zz_read()
	!call compute_energy_read_init()
	!call compute_energy()
	call gradient_opti_read()
	!call gradient_opti()
	!call SR()
	!call generating_func()
end program
