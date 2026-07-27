;-----------------------------------------
; t_adv_cfd_write.ncl
; Compute horizontal advection of T and its gradients
; using advect_variable_cfd on a regional grid
;-----------------------------------------
begin
   infile  = "/home/lacrio/DATA/term_cal/era5_ml_recon_p/era5_ml_tuvwp_20210208_20210212.nc"
   outfile = "/home/lacrio/DATA/term_cal/budget_ml/budget_era5_ml_20210208_20210212_new.nc"
  ;infile  = input
  ;outfile = output

  if (.not. fileexists(infile)) then
    print("❌ File not found: " + infile)
    exit
  end if

  ; Read
  f = addfile(infile,"r")
  T = f->t         ; K
  U = f->u         ; m/s
  V = f->v         ; m/s
  w = f->w         ; Pa/s
  P = f->p         ; Pa
  
  print("✅ opened file and read t,u,v")
  printVarSummary(T)
  print("")

  ; Ensure latitude increasing (South -> North) for all fields
  lat = T&latitude
  lon = T&longitude
  if (lat(0) .gt. lat(1)) then
    T = T(:,:,::-1,:)
    U = U(:,:,::-1,:)
    V = V(:,:,::-1,:)
    P = P(:,:,::-1,:)
    lat = tofloat(T&latitude)
    lon = tofloat(T&longitude)
  end if
  print("✅ pre-adv ok: lat = " + lat(0) + " ... " + lat(dimsizes(lat)-1))
  print("")


  ;===============================
  ; TIME (seconds)
  ;===============================
  time = todouble(f->valid_time)
  time = time - time(0)
  time@units = "seconds since start"

  ;===============================
  ; dT/dt
  ;===============================
  dT_dt = center_finite_diff_n(T, time, False, 0, 0)
  copy_VarCoords(T, dT_dt)
  dT_dt@long_name = "dT/dt"
  dT_dt@units = "K/s"


  rad = get_d2r("float")
  re  = 6.371e6  ; Earth radius in meters

  printVarSummary(T)
  printVarSummary(lat)
  printVarSummary(lon)

  ;=======================
  ; Compute horizontal moisture advection
  ; adv_t = - (u ∂T/∂x + v ∂T/∂y)
  ;=======================

  dT_dx = center_finite_diff_n(T, lon * rad, True, 0, 3) / conform(T, re * cos(lat * rad), 2)
  dT_dy = center_finite_diff_n(T, lat * rad, False, 0, 2) / re

  adv_T_zonal      = -U * dT_dx
  adv_T_meridional = -V * dT_dy
  Tadv = adv_T_zonal + adv_T_meridional
  copy_VarCoords(T, Tadv)
  copy_VarCoords(T, adv_T_zonal)
  copy_VarCoords(T, adv_T_meridional)

  ; Nice attributes
  Tadv@long_name = "temp advection"
  Tadv@units     = "K/s"

  adv_T_zonal@long_name = "adv T zonal"
  adv_T_zonal@units     = "K/s"

  adv_T_meridional@long_name = "adv T meridional"
  adv_T_meridional@units     = "K/s"


  dT_dp = (center_finite_diff_n(T, P, False, 0, 1)) 
  adv_T_vertical   = -w * dT_dp
  copy_VarCoords(T, adv_T_vertical)
  adv_T_vertical@long_name = "temp advection"
  adv_T_vertical@units     = "K/s"
  printMinMax(adv_T_vertical(0,0,:,:), True)
  print("✅ vertical adv + grads ok")

  ;===============================
  ; RESIDUAL (DIABATIC TERM)
  ;===============================
  RES = dT_dt + Tadv + adv_T_vertical

  copy_VarCoords(T, RES)
  RES@long_name = "Residual (diabatic heating)"
  RES@units = "K/s"

  ; ---- Write output (NetCDF-4 supports int64 time coords)
  if (fileexists(outfile)) then
    system("/bin/rm -f " + outfile)
  end if
  setfileoption("nc","Format","netcdf4")
  fout = addfile(outfile,"c")

  printVarSummary(dT_dt)
  print(dT_dt&valid_time)

  fout->dT_dt   = dT_dt

  fout->t_adv_h = Tadv
  fout->t_adv_z  = adv_T_zonal
  fout->t_adv_m  = adv_T_meridional

  fout->t_adv_v  = adv_T_vertical

  fout->Q  = RES

  print("✅ wrote: " + outfile)
end
