module datas
    use Tensor_type
	use Dimension_typede
    use OtherFunction
    !use usefull_function
    implicit none
     
   integer,parameter :: Dc=12
    
   integer,parameter :: l=3
   integer,parameter :: base=3
   integer,parameter :: n=2**(l-1)*base
    
   integer,parameter :: D = 8
    
   double precision :: j222=0.5d0
    
   double precision :: bond_index=0.0d0
    
    
   type(Tensor) :: Tin(n,n)
   integer :: Tin_stat=0
    
   type node
       type(Tensor) :: A
       type(Tensor) :: A1,A2,A3,A4
	   type(Tensor) :: BR,BD            !only store right and down bond of a node
	   type(Tensor) :: B13,B24
       integer :: node_stat=0           !label if SVDed  
       !integer :: bond_stat=0           !1 for BL,BR,BU,BD are not Id, 0 for Id.
   end type
    
   type impurity
	   type(node) :: nd
	   integer :: pos(2)=0
	   integer :: imp_stat=0            !0=not allocated, 1=normal, -1=defect, 2=not rank-4 tensor
   end type
    
   type tn                              !a TN at specific step of TRG
       type(node),allocatable :: Tt(:,:)
       integer :: tn_stat=0             !label if initialized
	   integer :: num_imp=0			    !number of impurity tensor
	   type(impurity),allocatable :: imp(:) 
   end type
   
   type eg_site
	   !         1------x----2
	   !         |\          |
	   !         | \         |
	   !         y   z       |
	   !         |     \      \
	   !         |      \      \
	   !         4        3    |
	   !         |_____________w 
	   !
	   double precision :: egx           
	   double precision :: egy
	   double precision :: egz
	   double precision :: egw
   end type
    
    

   type spinconfig
       type(Tensor) :: s
       type(tn) :: Tensor(2*l-1)
       integer :: spin_stat=0
        
	   type(eg_site) :: spin_eg(n,n)
       double precision :: spin_weight=1.0d0
       double precision :: spin_energy=0.0d0
       double precision :: spin_energy_x=0.0d0
       double precision :: spin_energy_y=0.0d0
       double precision :: spin_energy_z=0.0d0
       double precision :: spin_energy_w=0.0d0
       !integer :: spin_energy_stat=0          !label if the energy is calculated
        
       integer :: spin_channel=1
        
       type(tn) :: weight_gradient
        
        
       !integer :: eigen_quantity_stat=0      !label if the following quantities (which are has Sz eigenstates) calculated
       double precision :: Sz_r0(n/2)   ! correlation function of <Sz(i,j)Sz(i+r,j)>
       double precision :: Sz_rr(n/2)   ! correlation function of <Sz(i,j)Sz(i+r,j+r)>
       double precision :: Ez            ! energy in the z direction 
        
        
        
       !integer :: spin_cor_stat=0       !label if the spin_correlations calculated 
        
       double precision :: S_r0(n/2)    ! correlation function of <S(i,j)S(i+r,j)>
       double precision :: S_rr(n/2)    ! correlation function of <S(i,j)S(i+r,j+r)>
        
       double precision :: Dx_r0(n/2)    ! correlation function of <S(i,j)S(i+1,j)S(i+r,j)S(i+r+1,j)>
       double precision :: Dx_rr(n/2)    ! correlation function of <S(i,j)S(i+1,j)S(i+r,j+r)S(i+r+1,j+r)>
        
       !Dx should equal 3*Dzx
       double precision :: Dzx_r0(n/2)    ! correlation function of <Sz(i,j)Sz(i+1,j)S(i+r,j)S(i+r+1,j)>
       double precision :: Dzx_rr(n/2)    ! correlation function of <Sz(i,j)Sz(i+1,j)S(i+r,j+r)S(i+r+1,j+r)>
        
   end type
     
    
    
    

   
end module
