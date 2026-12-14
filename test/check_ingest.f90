!> Wave 16 verification suite for pure-Fortran ESRI ASCII Grid (.asc) ingest
!> and quantitative Marshall-Palmer radar + orography scene-pack analytics.
program check_ingest
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_sha256, only: sha256_file
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_scene, only: scene_pack_t, scene_init, scene_destroy, scene_read, scene_compute_checksum
  use swirltran_scene_display, only: scene_prov_t, scene_prov_init_default, &
       scene_read_provenance, scene_is_nodata
  use swirltran_ingest, only: asc_grid_t, radar_stats_t, asc_read_grid, &
       asc_destroy, asc_import_to_scene_pack, npy_read_to_scene_pack, &
       npy_import_to_scene_pack, csv_read_to_scene_pack, csv_import_to_scene_pack, &
       asc_resample_bilinear, asc_to_bathymetry, asc_to_obstacle_mask, &
       marshall_palmer_mmhr, analyze_scene_pack, write_radar_analysis
  use swirltran_swe, only: swe_sim_t, swe_init, swe_destroy, swe_step, &
       swe_set_bathymetry_rest, swe_init_terrain_tsunami
  implicit none

  integer :: failures

  failures = 0
  call test_marshall_palmer_oracle()
  call test_esri_asc_import_and_roundtrip()
  call test_npy_and_csv_ingest()
  call test_tensor_layout_and_extent()
  call test_radar_and_orography_analytics()
  call test_terrain_bathymetry_and_obstacles()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_ingest: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_ingest: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_marshall_palmer_oracle()
    real(dp) :: r0, r20, r40, r_ref40

    ! Exact Z = 200 * R^1.6 checks:
    !   dBZ = -32 (clear air) -> 0.0 mm/hr
    !   dBZ = 23.0103 (Z = 200) -> R = 1.000 mm/hr
    !   dBZ = 40.0 (Z = 10000) -> R = 50^(1/1.6) = 11.5316 mm/hr
    r0  = marshall_palmer_mmhr(-32.0_dp)
    r20 = marshall_palmer_mmhr(10.0_dp * log10(200.0_dp))
    r40 = marshall_palmer_mmhr(40.0_dp)
    r_ref40 = (10000.0_dp / 200.0_dp)**(1.0_dp / 1.6_dp)

    call expect(r0 == 0.0_dp, 'Marshall-Palmer clear air (-32 dBZ) == 0 mm/hr')
    call expect(abs(r20 - 1.0_dp) <= 1.0e-12_dp, 'Marshall-Palmer Z=200 == 1.0 mm/hr')
    call expect(abs(r40 - r_ref40) <= 1.0e-10_dp, 'Marshall-Palmer 40 dBZ matches exact Z-R')
  end subroutine test_marshall_palmer_oracle

  subroutine test_esri_asc_import_and_roundtrip()
    character(len=*), parameter :: ASC_FILE = 'build_test_dem.asc'
    character(len=*), parameter :: OUT_DIR  = 'build_test_asc_pack'
    type(asc_grid_t) :: ag
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: st
    character(len=8) :: ck
    integer :: u, ios

    open(newunit=u, file=ASC_FILE, status='replace', action='write', iostat=ios)
    write(u, '(a)') 'ncols         4'
    write(u, '(a)') 'nrows         3'
    write(u, '(a)') 'xllcorner     -123.0'
    write(u, '(a)') 'yllcorner     47.0'
    write(u, '(a)') 'cellsize      0.25'
    write(u, '(a)') 'NODATA_value  -9999'
    ! North row (j=3): peak 1200m + one NODATA cell
    write(u, '(a)') '100.0 1200.0 800.0 -9999'
    ! Middle row (j=2)
    write(u, '(a)') '50.0  400.0  300.0 20.0'
    ! South row (j=1)
    write(u, '(a)') '0.0   10.0   15.0  5.0'
    close(u)

    call asc_read_grid(ASC_FILE, ag, st)
    call expect(status_is_ok(st) .and. ag%ncols == 4 .and. ag%nrows == 3, &
         'asc_read_grid parses 4x3 ESRI ASCII Grid header')
    call expect(abs(ag%vals(2, 3) - 1200.0_sp) < 1.0e-4_sp .and. &
                abs(ag%vals(1, 1) - 0.0_sp) < 1.0e-4_sp .and. &
                abs(ag%vals(4, 3) - (-9999.0_sp)) < 1.0e-3_sp, &
         'asc_read_grid flips north-to-south rows and preserves NODATA')
    call asc_destroy(ag)

    call make_tmp_dir(OUT_DIR)
    call asc_import_to_scene_pack(ASC_FILE, OUT_DIR, 'terrain_m', 'm', ck, st)
    call expect(status_is_ok(st) .and. ck /= '00000000', &
         'asc_import_to_scene_pack compiles .asc into SWRLPK01 + provenance.nml')

    call scene_read(sc, OUT_DIR, st)
    call expect(status_is_ok(st) .and. sc%nx == 4 .and. sc%ny == 3, &
         'scene_read loads imported .asc scene pack cleanly')
    call scene_read_provenance(sc, OUT_DIR, prov, st)
    call expect(status_is_ok(st) .and. prov%loaded .and. prov%has_bbox .and. &
         abs(prov%lon_min - (-123.0_dp)) < 1.0e-6_dp .and. &
         abs(prov%lat_max - 47.75_dp) < 1.0e-6_dp, &
         'imported provenance.nml preserves exact geographic bounding box')
    call check_digest(ASC_FILE, prov)

    call scene_destroy(sc)
    call remove_tmp_dir(OUT_DIR)
    open(newunit=u, file=ASC_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete', iostat=ios)

    ! Reject Fortran list-directed '/' bypass inside ESRI .asc raster data.
    open(newunit=u, file=ASC_FILE, status='replace', action='write', iostat=ios)
    write(u, '(a)') 'ncols 2'
    write(u, '(a)') 'nrows 2'
    write(u, '(a)') 'xllcorner 0.0'
    write(u, '(a)') 'yllcorner 0.0'
    write(u, '(a)') 'cellsize 1.0'
    write(u, '(a)') '1.0 /'
    write(u, '(a)') '2.0 3.0'
    close(u)
    call asc_read_grid(ASC_FILE, ag, st)
    call expect(.not. status_is_ok(st), 'asc_read_grid rejects list-directed / bypass')
    open(newunit=u, file=ASC_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete', iostat=ios)
  end subroutine test_esri_asc_import_and_roundtrip

  subroutine test_npy_and_csv_ingest()
    character(len=*), parameter :: NPY_FILE = 'build_test_tensor.npy'
    character(len=*), parameter :: CSV_FILE = 'build_test_grid.csv'
    character(len=*), parameter :: OUT_NPY  = 'build_test_npy_pack'
    character(len=*), parameter :: OUT_CSV  = 'build_test_csv_pack'
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: st
    character(len=8) :: ck
    character(len=64) :: hdr_str
    character(len=1) :: magic(6), ver(2), hl2(2)
    real(sp) :: payload(12)
    integer :: u, ios, hlen, i

    ! 1. Write valid NumPy v1.0 3D float32 tensor: shape (2, 2, 3) -> nt=2, ny=2, nx=3.
    hdr_str = "{'descr': '<f4', 'fortran_order': False, 'shape': (2, 2, 3), }"
    hlen = len_trim(hdr_str) + 1
    magic(1) = achar(147); magic(2) = 'N'; magic(3) = 'U'
    magic(4) = 'M'; magic(5) = 'P'; magic(6) = 'Y'
    ver(1) = achar(1); ver(2) = achar(0)
    hl2(1) = achar(hlen); hl2(2) = achar(0)
    do i = 1, 12
      payload(i) = real(i * 10, sp)
    end do
    open(newunit=u, file=NPY_FILE, access='stream', form='unformatted', &
         status='replace', action='write', iostat=ios)
    write(u) magic, ver, hl2, hdr_str(1:hlen - 1), achar(10), payload
    close(u)

    call npy_read_to_scene_pack(NPY_FILE, 'density', 'kg/m3', sc, prov, st)
    call expect(status_is_ok(st) .and. sc%nx == 3 .and. sc%ny == 2 .and. sc%nt == 2, &
         'npy_read_to_scene_pack parses 3D (2,2,3) float32 tensor cleanly')
    if (status_is_ok(st)) then
      ! Row 1 of frame 1 (10,20,30) maps to north row j=2; row 2 (40,50,60) maps to j=1.
      call expect(abs(sc%data(1, 2, 1, 1) - 10.0_sp) < 1.0e-4_sp .and. &
                  abs(sc%data(3, 1, 1, 1) - 60.0_sp) < 1.0e-4_sp .and. &
                  abs(sc%data(3, 1, 1, 2) - 120.0_sp) < 1.0e-4_sp, &
           'npy_read_to_scene_pack preserves C-order frame/row/col indexing')
      call check_digest(NPY_FILE, prov)
      call expect(sc%payload_checksum == scene_compute_checksum(sc), 'raw NPY reports the scene checksum')
      call scene_destroy(sc)
    end if

    call make_tmp_dir(OUT_NPY)
    call npy_import_to_scene_pack(NPY_FILE, OUT_NPY, 'density', 'kg/m3', ck, st)
    call expect(status_is_ok(st) .and. ck /= '00000000', &
         'npy_import_to_scene_pack writes verified SWRLPK01 pack')
    call remove_tmp_dir(OUT_NPY)
    open(newunit=u, file=NPY_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete', iostat=ios)

    ! 2. Write gridded CSV with comment, text header, and missing NA token.
    open(newunit=u, file=CSV_FILE, status='replace', action='write', iostat=ios)
    write(u, '(a)') '# Home weather station grid'
    write(u, '(a)') 'c1,c2,c3'
    write(u, '(a)') '12.5, 18.0, NA'
    write(u, '(a)') '9.0, 14.5, 21.0'
    close(u)

    call csv_read_to_scene_pack(CSV_FILE, 'temp_c', 'C', sc, prov, st)
    call expect(status_is_ok(st) .and. sc%nx == 3 .and. sc%ny == 2, &
         'csv_read_to_scene_pack parses commented CSV with header row')
    if (status_is_ok(st)) then
      call expect(abs(sc%data(1, 2, 1, 1) - 12.5_sp) < 1.0e-4_sp .and. &
                  abs(sc%data(3, 2, 1, 1) - sc%nodata_value) < 1.0_sp .and. &
                  abs(sc%data(3, 1, 1, 1) - 21.0_sp) < 1.0e-4_sp, &
           'csv_read_to_scene_pack maps NA to NODATA and preserves values')
      call check_digest(CSV_FILE, prov)
      call expect(sc%payload_checksum == scene_compute_checksum(sc), 'raw CSV reports the scene checksum')
      call scene_destroy(sc)
    end if

    call make_tmp_dir(OUT_CSV)
    call csv_import_to_scene_pack(CSV_FILE, OUT_CSV, 'temp_c', 'C', ck, st)
    call expect(status_is_ok(st) .and. ck /= '00000000', &
         'csv_import_to_scene_pack writes verified SWRLPK01 pack')
    call remove_tmp_dir(OUT_CSV)
    open(newunit=u, file=CSV_FILE, status='replace', action='write')
    write(u, '(a)') '1,bad', '2,3', '4,5'
    close(u)
    call csv_read_to_scene_pack(CSV_FILE, 'x', '1', sc, prov, st)
    call expect(.not. status_is_ok(st), 'mixed first data row cannot silently become a header')
    open(newunit=u, file=CSV_FILE, status='replace', action='write')
    write(u, '(a)') '-9999,-9998,', '2,3,4'
    close(u)
    call csv_read_to_scene_pack(CSV_FILE, 'x', '1', sc, prov, st)
    call expect(status_is_ok(st), 'trailing empty cell is preserved')
    if (status_is_ok(st)) then
      call expect(abs(prov%scale_min + 9998.0_sp) < 1e-5_sp .and. &
           scene_is_nodata(sc%data(3, 2, 1, 1), sc%nodata_value) .and. &
           .not. scene_is_nodata(sc%data(2, 2, 1, 1), sc%nodata_value), 'exact missing code excluded from scale')
      call scene_destroy(sc)
    end if
    open(newunit=u, file=CSV_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete', iostat=ios)
  end subroutine test_npy_and_csv_ingest

  subroutine check_digest(path, prov)
    character(len=*), intent(in) :: path
    type(scene_prov_t), intent(in) :: prov
    character(len=64) :: digest
    type(status_t) :: st
    call sha256_file(path, digest, st)
    call expect(status_is_ok(st) .and. digest == prov%archive_sha256 .and. digest /= repeat('0', 64), &
         'provenance records the source bytes of ' // path)
  end subroutine check_digest

  subroutine test_tensor_layout_and_extent()
    character(len=*), parameter :: file = 'build_test_layout.npy', pack = 'build_test_layout_pack'
    character(len=*), parameter :: prefix = achar(147)//'NUMPY'//achar(3)//achar(0)
    character(len=115) :: hdr
    character(len=8) :: ck
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: st
    integer :: u, k
    real(dp) :: data(513, 2, 2, 2)

    ! More than 256 frame labels and more than one 4096-element input block.
    data = reshape([(real(k, dp), k=1,size(data))], shape(data))
    hdr = "{'shape':(513,2,2,2), 'descr':'<f8', 'fortran_order': True, }"
    open(newunit=u, file=file, access='stream', form='unformatted', status='replace')
    write(u) prefix, achar(116), repeat(achar(0), 3), hdr, achar(10), data
    close(u)
    call make_tmp_dir(pack)
    call npy_import_to_scene_pack(file, pack, 'speed', 'm/s', ck, st)
    call expect(status_is_ok(st), 'Fortran-order v3 float64 tensor imports')
    if (status_is_ok(st)) call scene_read(sc, pack, st)
    if (status_is_ok(st)) call scene_read_provenance(sc, pack, prov, st)
    call expect(status_is_ok(st), 'long tensor round trips through pack and provenance')
    if (status_is_ok(st)) then
      call expect(prov%n_times == 513 .and. prov%valid_utc(513) == 'NPY-FRAME-0513', 'last frame retains its label')
      call expect(abs(sc%data(2,1,2,513) - data(513,2,2,2)) < 1e-6_dp .and. &
           abs(sc%data(1,2,2,3) - data(3,2,1,1)) < 1e-6_dp, 'channel, north row and final block indexing')
      call check_digest(file, prov)
    end if
    call scene_destroy(sc)
    call remove_tmp_dir(pack)
    do k = 1, 7
      select case (k)
      case (1)
        hdr = "{'descr':'<f8', 'fortran_order':False, 'shape':(2,2)}"
      case (2)
        hdr = "{'descr':'<f8', 'fortran_order':False, 'shape':(2,3)}"
      case (3)
        hdr = "{'descr':'<f8', 'fortran_order':False, 'shape':(2,2)}"
      case (4)
        hdr = "{'descr':'<f8', 'shape':(2,2)}"
      case (5)
        hdr = "{'descr':'<f8', 'fortran_order':False, 'fortran_order':True, 'shape':(2,2)}"
      case (6)
        hdr = "{'descr':'<f8', 'fortran_order':False, 'shape':(2,,2)}"
      case (7)
        hdr = "{'descr':'<f8', 'fortran_order':False, 'shape':(2,2,3,4,1)}"
      end select
      open(newunit=u, file=file, access='stream', form='unformatted', status='replace')
      write(u) prefix, achar(116), repeat(achar(0), 3), hdr, achar(10)
      write(u) int(z'7FF0000000000001', i64), int(z'7FF0000000000000', i64), huge(0.0_dp), -9998.0_dp
      if (k == 3) write(u) 'X'
      close(u)
      call npy_read_to_scene_pack(file, 'x', '1', sc, prov, st)
      if (k == 1) then
        call expect(status_is_ok(st), 'NaN, infinity and float32 overflow are mapped to missing data')
        if (status_is_ok(st)) then
          call expect(count(abs(sc%data - sc%nodata_value) < 1e-6_sp) == 3, 'exact missing count')
        end if
      else
        call expect(.not. status_is_ok(st) .and. .not. allocated(sc%data), 'reject malformed NPY before allocation')
      end if
      call scene_destroy(sc)
    end do
    open(newunit=u, file=file, status='old')
    close(u, status='delete')
  end subroutine test_tensor_layout_and_extent

  subroutine test_radar_and_orography_analytics()
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(radar_stats_t) :: rs
    type(status_t) :: st

    call scene_init(sc, 8, 6, 1, 2, st)
    sc%scene_kind = 'archive'
    sc%scene_id = 'synthetic_radar_analytics_oracle'
    sc%field_names(1) = 'reflectivity_dbz'; sc%field_units(1) = 'dBZ'
    sc%field_names(2) = 'terrain_m';        sc%field_units(2) = 'm'
    sc%nodata_value = -9999.0_sp
    sc%data(:, :, 1, 1) = -32.0_sp   ! clear air
    sc%data(:, :, 2, 1) = 50.0_sp    ! lowland 50m

    ! 2 lowland echo cells at 20 dBZ, 2 mountain (600m) echo cells at 40 dBZ, 2 NO_COVERAGE cells.
    sc%data(2, 2, 1, 1) = 20.0_sp
    sc%data(3, 2, 1, 1) = 20.0_sp
    sc%data(6, 5, 1, 1) = 40.0_sp; sc%data(6, 5, 2, 1) = 600.0_sp
    sc%data(7, 5, 1, 1) = 40.0_sp; sc%data(7, 5, 2, 1) = 600.0_sp
    sc%data(1, 6, 1, 1) = -9999.0_sp
    sc%data(8, 6, 1, 1) = -9999.0_sp

    call scene_prov_init_default(prov)
    prov%loaded = .true.
    prov%no_echo_threshold = -10.0_sp
    prov%has_bbox = .true.
    prov%lon_min = -124.0_dp; prov%lon_max = -122.0_dp
    prov%lat_min = 47.0_dp;   prov%lat_max = 48.0_dp
    prov%n_times = 1
    prov%valid_utc(1) = '2025-04-21T05:25:29Z'

    call analyze_scene_pack(sc, prov, 1, 1, rs)
    call write_radar_analysis(output_unit, sc, prov, rs)

    call expect(rs%n_valid == 46 .and. rs%n_nodata == 2 .and. rs%n_echo == 4, &
         'radar analytics counts valid, no-coverage, and echo cells exactly')
    call expect(abs(rs%mean_echo - 30.0_dp) < 1.0e-9_dp .and. abs(rs%max_valid - 40.0_dp) < 1.0e-9_dp, &
         'radar analytics mean echo (30 dBZ) and peak (40 dBZ) exact')
    call expect(rs%has_orography .and. rs%n_lowland_echo == 2 .and. rs%n_mountain_echo == 2 .and. &
         abs(rs%mean_lowland_dbz - 20.0_dp) < 1.0e-9_dp .and. &
         abs(rs%mean_mountain_dbz - 40.0_dp) < 1.0e-9_dp, &
         'orography split distinguishes lowland (20 dBZ) vs mountain (40 dBZ) echoes')
    call expect(rs%has_latlon .and. rs%centroid_lon > -123.0_dp .and. rs%centroid_lat > 47.5_dp, &
         'reflectivity-weighted centroid shifts toward stronger 40 dBZ NE core')
    call expect(rs%max_rain_mmhr > 11.0_dp .and. rs%mean_rain_mmhr > 5.0_dp, &
         'Marshall-Palmer rain rate matches 40 dBZ core')

    call scene_destroy(sc)
  end subroutine test_radar_and_orography_analytics

  subroutine test_terrain_bathymetry_and_obstacles()
    type(asc_grid_t) :: ag
    type(swe_sim_t) :: sim
    type(status_t) :: st
    real(dp), allocatable :: b_field(:, :), h_init(:, :)
    integer, allocatable :: mask(:, :)
    real(dp) :: max_dh, max_u, m0, m1
    integer :: step, n_solid

    call asc_read_grid('scenarios/cascade_ridge.asc', ag, st)
    call expect(status_is_ok(st) .and. ag%ncols == 32 .and. ag%nrows == 20, &
         'scenarios/cascade_ridge.asc parses cleanly as 32x20 ESRI ASCII Grid')
    if (.not. status_is_ok(st)) return

    ! 1. Bathymetry lake-at-rest invariance on real imported .asc terrain.
    call swe_init(sim, 48, 32, 6.283185307179586_dp, 1.0_dp, 9.81_dp, 0.8_dp, 0.0_dp, 0.008_dp, st)
    call expect(status_is_ok(st), 'swe_init succeeds for real-terrain bathymetry test')
    allocate(b_field(48, 32), h_init(48, 32), mask(48, 32))
    call asc_to_bathymetry(ag, 48, 32, sim%h0, b_field)
    call expect(minval(b_field) >= 0.0_dp .and. maxval(b_field) <= 0.7201_dp * sim%h0 .and. &
         maxval(b_field) > 0.5_dp * sim%h0, &
         'asc_to_bathymetry maps Cascade ridge into safe [0, 0.72*h0] bathymetry')

    call swe_set_bathymetry_rest(sim, b_field)
    h_init = sim%h
    do step = 1, 25
      call swe_step(sim)
    end do
    max_dh = maxval(abs(sim%h - h_init))
    max_u  = max(maxval(abs(sim%u)), maxval(abs(sim%v)))
    call expect(max_dh <= 1.0e-13_dp .and. max_u <= 1.0e-13_dp, &
         'imported .asc terrain preserves exact Sadourny lake-at-rest equilibrium')

    ! 2. Real-terrain tsunami mass conservation across Cascade seamounts.
    call swe_init_terrain_tsunami(sim, b_field)
    m0 = sum(sim%h)
    do step = 1, 40
      call swe_step(sim)
    end do
    m1 = sum(sim%h)
    call expect(abs(m1 - m0) / m0 <= 1.0e-12_dp, &
         'real-terrain tsunami conserves total water volume to <= 1e-12')

    ! 3. Terrain obstacle mask keeps domain borders clear and marks ridge peaks solid.
    call asc_to_obstacle_mask(ag, 48, 32, 0.55_dp, mask)
    n_solid = count(mask == 0)
    call expect(n_solid > 20 .and. n_solid < 48 * 32 / 2, &
         'asc_to_obstacle_mask produces interior ridge obstacle cells')
    call expect(all(mask(:, 1) == 1) .and. all(mask(:, 32) == 1) .and. &
                all(mask(1, :) == 1) .and. all(mask(48, :) == 1), &
         'asc_to_obstacle_mask preserves open fluid boundary margins')

    deallocate(b_field, h_init, mask)
    call swe_destroy(sim)
    call asc_destroy(ag)
  end subroutine test_terrain_bathymetry_and_obstacles

  subroutine make_tmp_dir(d)
    character(len=*), intent(in) :: d
    character(len=32) :: os_val
    integer :: os_len, ex_st, cmd_st
    os_val = ''
    call get_environment_variable('OS', os_val, length=os_len)
    if (os_len > 0 .and. index(os_val, 'Windows') > 0) then
      call execute_command_line('if not exist ' // trim(d) // ' mkdir ' // trim(d), &
           wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    else
      call execute_command_line('mkdir -p ' // trim(d), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    end if
  end subroutine make_tmp_dir

  subroutine remove_tmp_dir(d)
    character(len=*), intent(in) :: d
    character(len=32) :: os_val
    integer :: os_len, ex_st, cmd_st
    os_val = ''
    call get_environment_variable('OS', os_val, length=os_len)
    if (os_len > 0 .and. index(os_val, 'Windows') > 0) then
      call execute_command_line('if exist ' // trim(d) // ' rmdir /s /q ' // trim(d), &
           wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    else
      call execute_command_line('rm -rf ' // trim(d), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    end if
  end subroutine remove_tmp_dir

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_ingest
