! HND XX
! HND XX This file is part of the TurboGAP code
! HND XX
! HND XX gpu_context.f90, the shared GPU device context
! HND XX
module gpu_context

! The device state that the electrostatics, SOAP and experimental-observable
! paths all touch. It used to be declared in turbogap.f90 and reached by host
! association, which is why no one of those blocks could be lifted out of the
! driver: each one names the stream and the batch storage, and so does the code
! around it.
!
! Holding it here rather than passing it means an extraction stays a verbatim
! move -- the lifted code keeps the same names, and the driver's existing uses
! are untouched. That is the same reason gap_backend_gpu's ten buffers became
! module state.
!
! Deliberately NOT here:
!   * omp_task, n_omp -- omp_task is intended to be OpenMP-private (see the
!     '!$omp parallel private(omp_task)' and '!$OMP PRIVATE(i, omp_task, ...)'
!     directives in turbogap.f90). Making a thread-private index into shared
!     module state would be a correctness bug the moment -fopenmp is enabled.
!     The arrays indexed BY it (gpu_streams, cublas_handles) are shared and do
!     belong here; the index does not.
!   * i_beg_list / i_end_list / j_beg_list / j_end_list -- the batch
!     decomposition. These are recomputed per snapshot and handed to
!     neighbors.f90 as intent(out); they read as data flowing through the
!     driver, not as context, so they are passed as arguments.
!   * params%gpu_batched, params%gpu_n_batches, params%gpu_max_batch_size --
!     input parameters, already carried by params.

   use kinds
   use iso_c_binding
   use types, only: gpu_storage_type, gpu_neigh_storage_type, &
                    gpu_host_batch_storage_type, input_parameters
   use F_B_C
!$ use omp_lib

   implicit none

   public

! The default stream and cuBLAS handle, created once at start-up.
   type(c_ptr) :: cublas_handle
   type(c_ptr) :: gpu_stream

! Per-OpenMP-task streams and handles. Shared arrays, indexed by the
! thread-private omp_task.
   type(c_ptr), allocatable :: cublas_handles(:)
   type(c_ptr), allocatable :: gpu_streams(:)

! Device-side storage for the batched experimental-observable paths.
! gpu_batch_storage is indexed
!   gpu_batch_storage(i_batch) % host(i_n_dim_idx) % pair_distribution_h(1:n_samples)
   type(gpu_storage_type), allocatable :: gpu_exp(:)
   type(gpu_neigh_storage_type), allocatable :: gpu_neigh(:)
   type(gpu_host_batch_storage_type), allocatable :: gpu_batch_storage(:)

! Running total of device memory handed out, for the end-of-run report.
   real(dp) :: gpu_memory_usage = 0.d0
!  What the input asked for, kept so the per-step batch count is computed
!  against it rather than against whatever the previous step arrived at.
!  gpu_batches_for_gb only ever raises its argument, so feeding last step's
!  answer back in makes the count a ratchet that never comes down.
   integer :: gpu_n_batches_floor = 1

! The device memory budget this rank may use, in bytes. Set by
! gpu_memory_budget_init from the device's own free memory; zero means it was
! never established and every caller falls back to the input's fixed keywords.
   integer(c_size_t) :: gpu_mem_budget = 0_c_size_t

contains

!  Establish the device memory budget, and report it.
!
!  Called once, after gpu_set_device and before anything allocates. It has to be
!  after the device is chosen -- hipMemGetInfo on an uninitialised context
!  returns the wrong card -- and before the first allocation, or the "free"
!  figure already has TurboGAP's own buffers subtracted from it.
!
!  Why a FRACTION of free rather than all of it. Three things are not visible
!  here and all of them consume device memory: cuBLAS/cutlass workspaces, the
!  driver's own context growth, and fragmentation inside the stream-ordered
!  pool, which can refuse a large contiguous request while reporting plenty
!  free. Sizing batches to 100% of free reliably produces a run that dies near
!  the end, which is the worst time.
!
!  n_ranks_on_device divides the budget. One rank per GPU is the arrangement the
!  slurm scripts make, but nothing enforces it, and two ranks each sizing their
!  batches to the whole card is a guaranteed failure that looks like a code bug.
   subroutine gpu_memory_budget_init(params, rank, ntasks)
      type(input_parameters), intent(inout) :: params
      integer, intent(in) :: rank
      integer, intent(in) :: ntasks

      integer(c_size_t) :: dev_free, dev_total, live, peak
      real(dp) :: budget_gb
      real(dp) :: free_gb
      integer :: n_devices
      integer :: n_ranks_on_device

      call gpu_mem_stats(dev_free, dev_total, live, peak)
      free_gb = real(dev_free, dp)/1024.d0**3

!     This many ranks are looking at the same free memory and would each
!     budget all of it. One rank per GPU is the usual slurm arrangement and
!     makes this 1.
      n_devices = max(1, int(gpu_device_count()))
      n_ranks_on_device = ranks_sharing_device(ntasks, n_devices)
!     Ranks sharing a card without the MPS daemon time-slice it; with MPS their
!     kernels and host phases overlap.
      if (n_ranks_on_device > 1 .and. rank == 0 .and. .not. mps_running()) then
         write (*, '(A,I0,A)') ' <<<< GPU >>>> ', n_ranks_on_device, ' ranks share each GPU without the MPS daemon, '// &
            'so their kernels take turns on it;'
         write (*, '(A)') ' <<<< GPU >>>> start it (nvidia-cuda-mps-control -d) to run them side by side'
      end if

      if (params%gpu_mem_fraction <= 0.d0) then
!        Opted out: the input's own max_Gbytes_per_process and gpu_n_batches
!        stand exactly as written. Still report, because knowing the card has
!        5.7 GB while max_Gbytes_per_process says 1.0 is most of the diagnosis.
         gpu_mem_budget = 0_c_size_t
         if (rank == 0) then
            write (*, '(A,F8.3,A,F8.3,A)') ' <<<< GPU MEM >>>> device has ', free_gb, &
               ' GB free of ', real(dev_total, dp)/1024.d0**3, ' GB'
            write (*, '(A,F8.3,A)') ' <<<< GPU MEM >>>> budgeting is OFF; max_Gbytes_per_process = ', &
               params%max_Gbytes_per_process, ' as given'
            write (*, '(A)') ' <<<< GPU MEM >>>> set gpu_mem_fraction (e.g. 0.8) to size it from the device'
         end if
      else
         budget_gb = params%gpu_mem_fraction*free_gb/dfloat(max(1, n_ranks_on_device))
         gpu_mem_budget = int(budget_gb*1024.d0**3, c_size_t)

!        max_Gbytes_per_process is the SOAP loop's divisor: get_number_of_atom_pairs
!        splits the descriptor loop until an estimated batch fits inside it. It
!        defaults to 1.0 GB, a number chosen with no reference to any device, so
!        on this card it asks for 6x more batches than necessary and on a 80 GB
!        card 80x. Overwriting it here is the whole point of the keyword -- unless
!        the input named it, which wins here as it does on the host.
!        ... but not more than gpu_batch_gbytes. The ceiling above is about what
!        fits; this is about what is fast. Negative means auto, an eighth of the
!        budget: fastest on both an RTX A2000 (0.5 of ~4.5 GB) and a GH200 (8 of
!        75 GB).
         if (.not. params%max_Gbytes_set) then
            params%max_Gbytes_per_process = budget_gb
            if (params%gpu_batch_gbytes < 0.d0) then
               params%gpu_batch_gbytes = budget_gb/8.d0
            end if
            if (params%gpu_batch_gbytes > 0.d0) then
               params%max_Gbytes_per_process = min(budget_gb, params%gpu_batch_gbytes)
            end if
         end if

         if (rank == 0) then
            write (*, '(A,F8.3,A,F8.3,A)') ' <<<< GPU MEM >>>> device has ', free_gb, &
               ' GB free of ', real(dev_total, dp)/1024.d0**3, ' GB'
            write (*, '(A,F6.3,A,I0,A,F8.3,A)') ' <<<< GPU MEM >>>> budget = ', params%gpu_mem_fraction, &
               ' x free / ', max(1, n_ranks_on_device), ' rank(s) = ', budget_gb, ' GB per rank'
            if (params%max_Gbytes_set) then
               write (*, '(A,F8.3)') ' <<<< GPU MEM >>>> max_Gbytes_per_process as given: ', &
                  params%max_Gbytes_per_process
            else
               write (*, '(A,F8.3)') ' <<<< GPU MEM >>>> max_Gbytes_per_process set from the device to ', &
                  params%max_Gbytes_per_process
               if (params%gpu_batch_gbytes > 0.d0 .and. params%max_Gbytes_per_process < budget_gb) then
                  write (*, '(A,F8.3,A)') ' <<<< GPU MEM >>>> batches capped at gpu_batch_gbytes = ', &
                     params%gpu_batch_gbytes, ' GB (speed, not capacity)'
               end if
            end if
         end if
      end if

!     So an out-of-memory abort can print the keyword and its value rather than
!     just "out of memory".
      gpu_n_batches_floor = max(1, params%gpu_n_batches)

      call gpu_mem_set_hint(params%max_Gbytes_per_process, params%gpu_n_batches)

   end subroutine gpu_memory_budget_init

!  Whether the MPS daemon is up, by its pid file in CUDA_MPS_PIPE_DIRECTORY
!  (/tmp/nvidia-mps by default); the control socket can outlive the daemon.
   logical function mps_running()
      character(len=4096) :: dir
      integer :: n
      integer :: stat

      call get_environment_variable("CUDA_MPS_PIPE_DIRECTORY", dir, length=n, status=stat)
      if (stat /= 0 .or. n == 0) dir = "/tmp/nvidia-mps"
      inquire (file=trim(dir)//"/nvidia-cuda-mps-control.pid", exist=mps_running)
   end function mps_running

!  The ranks on this node driving the same card as this one. Dividing the rank
!  count by the visible devices is right only when every rank sees every card:
!  under --gpu-bind each sees just its own, and that count made 4 ranks on 4
!  GH200s budget a quarter of a card each. Falls back to that count when the
!  card cannot be identified.
   integer function ranks_sharing_device(ntasks, n_devices)
#ifdef _MPIF90
      use mpi
#endif
      integer, intent(in) :: ntasks
      integer, intent(in) :: n_devices
#ifdef _MPIF90
      integer, allocatable :: keys(:)
      integer :: key
      integer :: shared_comm
      integer :: n
      integer :: ierr
#endif

      ranks_sharing_device = max(1, (ntasks + n_devices - 1)/n_devices)

#ifdef _MPIF90
      key = gpu_device_pci_key()
      call mpi_comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, &
                               MPI_INFO_NULL, shared_comm, ierr)
      if (ierr /= MPI_SUCCESS) return
      call mpi_comm_size(shared_comm, n, ierr)
      allocate (keys(1:n))
      call mpi_allgather(key, 1, MPI_INTEGER, keys, 1, MPI_INTEGER, shared_comm, ierr)
      if (ierr == MPI_SUCCESS .and. all(keys >= 0)) ranks_sharing_device = max(1, count(keys == key))
      deallocate (keys)
      call mpi_comm_free(shared_comm, ierr)
#endif

   end function ranks_sharing_device

!  How many batches a loop needs, given what one unbatched pass would cost.
!
!  need_gb comes from the caller because only the caller knows what its kernels
!  allocate. The tree already contains exactly this kind of estimate --
!  estimate_max_exp_forces_device_memory_usage enumerates the pdf/xrd buffers
!  one by one, and get_number_of_atom_pairs has the same thing for SOAP folded
!  into a 150-byte-per-pair constant -- so this is the consumer for them rather
!  than a competing model.
!
!  Two properties matter more than the arithmetic:
!
!  * It returns n_batches_in unchanged when budgeting is off
!    (gpu_mem_fraction = 0).
!
!  * It never returns FEWER batches than asked for. Raising the count is a
!    safety measure that cannot make a run fail; lowering it would override a
!    setting the user may have arrived at precisely because this estimate is
!    wrong for their system. The user's number is a floor, not a suggestion --
!    which is the answer to "it is likely that a manual setting is necessary".
   integer function gpu_batches_for_gb(need_gb, n_batches_in, n_sites, rank, what)
      real(dp), intent(in) :: need_gb
      integer, intent(in) :: n_batches_in
      integer, intent(in) :: n_sites
      integer, intent(in) :: rank
      character(len=*), intent(in) :: what

      real(dp) :: budget_gb

      gpu_batches_for_gb = n_batches_in

      if (gpu_mem_budget <= 0_c_size_t) return
      if (need_gb <= 0.d0) return

      budget_gb = real(gpu_mem_budget, dp)/1024.d0**3

      gpu_batches_for_gb = max(1, ceiling(need_gb/budget_gb))
!     A batch cannot be smaller than one site, so this is the hard ceiling. If
!     it is reached the estimate says one site's worth still does not fit, and
!     the run will fail however it is batched -- worth saying so rather than
!     letting it look like the batching handled it.
      if (gpu_batches_for_gb >= n_sites) then
         gpu_batches_for_gb = max(1, n_sites)
         if (rank == 0) then
            write (*, '(A,A,A)') ' <<<< GPU MEM >>>> WARNING: ', trim(what), &
               ' needs more memory than the device has even at one site per batch.'
            write (*, '(A)') ' <<<< GPU MEM >>>> This run is expected to fail. Reduce the cutoff, the'
            write (*, '(A)') ' <<<< GPU MEM >>>> number of samples, or the system size, or use more ranks.'
         end if
      end if

      if (gpu_batches_for_gb < n_batches_in) gpu_batches_for_gb = n_batches_in

      if (rank == 0 .and. gpu_batches_for_gb /= n_batches_in) then
         write (*, '(A,A,A,F12.3,A,F8.3,A,I0,A,I0)') ' <<<< GPU MEM >>>> ', trim(what), &
            ' needs ~', need_gb, ' GB, budget ', budget_gb, &
            ' GB/rank -> batches ', n_batches_in, ' -> ', gpu_batches_for_gb
      end if

   end function gpu_batches_for_gb

!  Print the ledger next to the device's own figures.
   subroutine gpu_memory_report(label)
      character(len=*), intent(in) :: label

      call gpu_mem_report(trim(label)//c_null_char)
   end subroutine gpu_memory_report

!  Which stream the calling thread owns.
!
!  The only correct answer is the thread's own index. Two threads running at
!  the same time must never be handed the same stream: the work they enqueue
!  would be serialised against each other (which defeats the point) and, worse,
!  a buffer one thread allocates stream-ordered could be freed by the other's
!  hipFreeAsync on the same stream while the first is still using it.
!
!  Both batched loops got this wrong in different ways, which is why it is a
!  function now rather than an expression repeated at each site:
!
!    * the pdf loop computed mod(i-1, n_omp)+1 and then assigned 1 over the
!      top unconditionally, so every batch used stream 1 whatever the build;
!    * the xrd loop kept mod(i-1, n_omp)+1, which is a property of the
!      ITERATION, not of the thread. Under any schedule that does not hand out
!      iterations strictly round-robin -- and static, the default, does not --
!      two concurrent threads can draw the same index.
!
!  Outside a parallel region omp_get_thread_num() is 0, so this returns 1 and
!  the serial path uses gpu_streams(1), exactly as before.
   integer function gpu_omp_task()
      implicit none

      gpu_omp_task = 1
!$    gpu_omp_task = omp_get_thread_num() + 1
   end function gpu_omp_task

!  Bring the device up, and take it down.
!
!  These two exist on both branches under the same names and the same argument
!  lists; the CPU branch's src/gpu_context.f90 implements them as empty stubs
!  and the Makefile compiles one or the other, exactly as it does for
!  gap_backend_cpu / gap_backend_gpu. The driver calls the names and never
!  learns which implementation it got, so ~50 lines of device set-up and
!  teardown stop being a difference between the two turbogap.f90 files.
!
!  n_omp is an OUT argument rather than another module variable, deliberately:
!  the CPU stub has a correct answer for it (one stream's worth of work), and
!  keeping it out of the module keeps the exclusion documented at the top of
!  this file intact.
   subroutine gpu_context_init(params, rank, n_omp)
      type(input_parameters), intent(in) :: params
      integer, intent(in) :: rank
      integer, intent(out) :: n_omp

      integer :: omp_task

      n_omp = 1

!     One visible device per rank; the slurm submission script arranges that.
      call gpu_set_device(rank)

      call create_cublas_handle(cublas_handle, gpu_stream)

      if (params%gpu_batched) then
!        One stream, deliberately, however many threads the run has.
!
!        The batch count is chosen so that ONE batch fits the device budget --
!        get_gpu_batches divides the work until the largest buffer, which is
!        n_samples x n_pairs x 8 bytes, is under max_Gbytes_per_process. Running
!        n_omp of them at once needs n_omp times that, and nothing divides the
!        budget by the concurrency. At 194400 atoms with a 12.6 A observable
!        cutoff the estimator asked for 201 GB against a 56 GB budget and split
!        it four ways; sixteen threads then tried to hold four of those at once
!        on a 95 GB card and the run died in cudaMalloc with "invalid argument".
!
!        The clamp this replaces could not have prevented that. It wrote a
!        SHARED n_omp_temp from every thread; it called omp_set_num_threads from
!        inside a parallel region, where it sets only the calling thread's own
!        control variable and not the master's; and it clamped against
!        params%gpu_n_batches while that still held the input default of 1,
!        because the real count is computed later, from the device, in
!        compute_exp_spectra. On this machine it produced sixteen streams.
!
!        Raising this needs the budget divided by the number of concurrent
!        batches, not the thread count clamped after the fact. It is worth
!        little as things stand: the device observable work is 0.8 s of a 10.8 s
!        step on the 7200-atom cell, while the neighbour loops that OPENMP=1 is
!        actually for are host work and thread freely.
         n_omp = 1
         allocate (cublas_handles(1:n_omp))
         allocate (gpu_streams(1:n_omp))
         do omp_task = 1, n_omp
            call create_cublas_handle(cublas_handles(omp_task), gpu_streams(omp_task))
         end do

         if (rank == 0) write (*, '(A,I0,A)') &
            ' <<<< OPENMP >>>> created ', n_omp, ' streams for the batched gpu calculation'
      end if

   end subroutine gpu_context_init

   subroutine gpu_context_finalize(params, n_omp)
      type(input_parameters), intent(in) :: params
      integer, intent(in) :: n_omp

      integer :: i

      if (params%gpu_batched) then
         do i = 1, n_omp
            call destroy_cublas_handle(cublas_handles(i), gpu_streams(i))
         end do
      end if

      call destroy_cublas_handle(cublas_handle, gpu_stream)
      call gpu_device_reset()

   end subroutine gpu_context_finalize

end module gpu_context
