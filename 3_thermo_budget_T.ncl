;-----------------------------------------
; t_adv_cfd_write.ncl
; Compute horizontal advection of T and its gradients
; using advect_variable_cfd on a regional grid
;-----------------------------------------
begin
   infile  = "/home/lacrio/DATA/term_cal/era5_ml_recon_p/era5_ml_tuvwp_20190131_20190208.nc"
   outfile = "/home/lacrio/DATA/term_cal/budget_ml/budget_era5_ml_20190131_20190208.nc"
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
    lat = T&latitude
    lon = T&longitude
  end if
  print("✅ pre-adv ok: lat = " + lat(0) + " ... " + lat(dimsizes(lat)-1))
  print("")


  ;===============================
  ; TIME (seconds)
  ;===============================
  time = todouble(f->valid_time)
  time = time - time(0)
  time@units = "seconds since start"
  ntime           = dimsizes(time)
  print(time)
  print(ntime)

  W = w
  P = P

  ;===============================
  ; dT/dt
  ;===============================
  dT_dt = center_finite_diff_n(T, time, False, 0, 0)
  copy_VarCoords(T, dT_dt)
  dT_dt@long_name = "dT/dt"
  dT_dt@units = "K/s"

  ; Regional grid ⇒ cyclic = False
  cyclic   = False
  longName = "temp advection (regional, CFD)"
  unitsAdv = "K/s"
  opt_adv  = 1      ; return [advection, zonal_grad, meridional_grad] as a list

  T_list = advect_variable_cfd(U, V, T, lat, lon, cyclic, longName, unitsAdv, opt_adv)

  Tadv =   -T_list[0]      ; K/s   (advection of temperature)
  copy_VarCoords(T, Tadv)

  Tgrx =   T_list[1]      ; K/m   (zonal gradient dT/dx)
  Tgry =   T_list[2]      ; K/m   (meridional gradient dT/dy)

  ; Nice attributes
  Tadv@long_name = "temp advection (CFD, regional)"
  Tadv@units     = "K/s"
  Tgrx@long_name = "dT/dx (CFD)"
  Tgrx@units     = "K/m"
  Tgry@long_name = "dT/dy (CFD)"
  Tgry@units     = "K/m"

  ; Quick sanity prints
  print("cfd: temp advection (K/s) :")
  printMinMax(Tadv(0,0,:,:), True)
  print("cfd: zonal gradient (K/m) :")
  printMinMax(Tgrx(0,0,:,:), True)
  print("cfd: meridional gradient (K/m) :")
  printMinMax(Tgry(0,0,:,:), True)
  print("✅ adv + grads ok")

  printVarSummary(T)
  printVarSummary(P)

  dT_dp = (center_finite_diff_n(T, P, False, 0, 1)) 
  adv_T_vertical   = -W * dT_dp

  copy_VarCoords(T, dT_dp)

  copy_VarCoords(T, adv_T_vertical)
  adv_T_vertical@long_name = "temp advection"
  adv_T_vertical@units     = "K/s"
  printMinMax(adv_T_vertical(0,0,:,:), True)
  print("✅ vertical adv + grads ok")
  ;=========================================
  ; Adiabatic term
  ;=========================================

  Rd    = 287.0
  Cp    = 1004.0
  kappa = Rd/Cp

  adiabatic = (kappa * T * W) / P

  copy_VarCoords(T, adiabatic)
  adiabatic@long_name = "Adiabatic temperature tendency"
  adiabatic@units = "K/s"

  ;=========================================
  ; Residual (Diabatic Heating)
  ;=========================================

  RES = dT_dt + Tadv + adv_T_vertical ;- adiabatic

  copy_VarCoords(T, RES)
  RES@long_name = "Residual diabatic heating"
  RES@units = "K/s"

  ; ---- Write output (NetCDF-4 supports int64 time coords)
  if (fileexists(outfile)) then
    system("/bin/rm -f " + outfile)
  end if
  setfileoption("nc","Format","netcdf4")
  fout = addfile(outfile,"c")

  printVarSummary(dT_dt)

  fout->T       = T

  fout->dT_dt   = dT_dt

  fout->t_adv_h = Tadv
  fout->tgradx  = Tgrx
  fout->tgrady  = Tgry

  fout->t_adv_v  = adv_T_vertical
  fout->dT_dp    = dT_dp
  fout->adiabatic  = adiabatic
  fout->Q  = RES

  print("✅ wrote: " + outfile)


end
