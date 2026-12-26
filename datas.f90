module datas
    use Tensor_type
	use Dimension_typede
    use OtherFunction
    !use usefull_function
    implicit none
     
#ifndef PBC_DC
#define PBC_DC 12
#endif
#ifndef PBC_L
#define PBC_L 2
#endif
#ifndef PBC_BASE
#define PBC_BASE 2
#endif
#ifndef PBC_D
#define PBC_D 8
#endif
   integer,parameter :: Dc=PBC_DC
    
   integer,parameter :: l=PBC_L
   integer,parameter :: base=PBC_BASE
   integer,parameter :: n=2**(l-1)*base
    
   integer,parameter :: D = PBC_D
    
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
    
   ! Valid for one fixed Tin, shared by proposals within one sweep or measurement.
   type energy_layer_cache
       type(node), allocatable :: site(:,:,:)
       integer, allocatable :: key(:,:,:), victim(:,:)
   end type

   type sweep_layer_cache
       type(node), allocatable :: split(:,:,:)
       integer, allocatable :: victim(:,:)
       integer(8), allocatable :: support(:,:,:), key(:,:,:,:)
   end type

   ! Owner: one collect_sr_samples call. Any update to Tin invalidates all entries.
   type plaquette_pool
       type(node), allocatable :: cell(:,:,:)
#ifdef PBC_POOL_TRACE
       integer(8) :: queries=0_8,hits=0_8
#endif
   end type

   type trial_cache
       type(plaquette_pool), pointer :: shared => null()
       logical :: compact_sr=.false.
       type(node), allocatable :: physical(:,:,:), plaquette(:,:,:)
       integer, allocatable :: key(:,:,:), victim(:,:), bits(:,:)
       type(energy_layer_cache), allocatable :: coarse(:)
       type(sweep_layer_cache), allocatable :: sweep(:)
       integer(8), allocatable :: packed(:)
       integer :: flipped_site(2)=0
       ! Owned by start_trial_cache; no shared or saved state between observations.
       type(node), allocatable :: side(:,:)
       integer :: side_key(2,9)=-1, side_next(2)=2
#ifdef PBC_SIDE_TRACE
       integer :: side_calls=0, side_hits(2)=0
#endif
   end type

   type impurity
	   type(node) :: nd
	   integer :: pos(2)=0
       integer :: flip_mask=0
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
       logical :: compact_sr=.false.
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
