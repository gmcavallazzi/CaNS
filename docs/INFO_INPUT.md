# About the input file `input.nml`

Consider the following input file as an example (corresponding to a turbulent plane channel flow). `&dns` defines a Fortran namelist containing all the necessary physical and computational parameters to set a case.


```fortran
&dns
ng(1:3) = 512, 256, 144
l(1:3) = 6., 3., 1.
gtype = 1, gr = 0.
cfl = 0.95, dtmax = 1.e5, dt_f = -1.
visci = 5640.
inivel = 'poi'
is_wallturb = T
nstep = 100000, time_max = 100., tw_max = 0.1
stop_type(1:3) = T, F, F
restart = F, is_overwrite_save = T, nsaves_max = 0
icheck = 10, iout0d = 10, iout1d = 100, iout2d = 500, iout3d = 10000, isave = 5000
cbcvel(0:1,1:3,1) = 'P','P',  'P','P',  'D','D'
cbcvel(0:1,1:3,2) = 'P','P',  'P','P',  'D','D'
cbcvel(0:1,1:3,3) = 'P','P',  'P','P',  'D','D'
cbcpre(0:1,1:3)   = 'P','P',  'P','P',  'N','N'
bcvel(0:1,1:3,1) =  0.,0.,   0.,0.,   0.,0.
bcvel(0:1,1:3,2) =  0.,0.,   0.,0.,   0.,0.
bcvel(0:1,1:3,3) =  0.,0.,   0.,0.,   0.,0.
bcpre(0:1,1:3  ) =  0.,0.,   0.,0.,   0.,0.
bforce(1:3) = 0., 0., 0.
is_forced(1:3) = T, F, F
velf(1:3) = 1., 0., 0.
dims(1:2) = 2, 2, ipencil_axis = 1
/
```
<details>

<summary>Tip for vim/nvim users</summary>
Consider adding the following lines in your `.vimrc` file for syntax highlighting of the namelist file:

```vim
if has("autocmd")
  au BufNewFile,BufRead *.nml set filetype=fortran
  au BufNewFile,BufRead *.namelist set filetype=fortran
endif
```

</details>

---
---

```fortran
ng(1:3) = 512, 256, 144
l(1:3) = 6., 3., 1.
gtype = 1, gr = 0.
```

These lines set the computational grid.

`ng(1:3)` and `l(1:3)` are the **number of points**  and **domain length** in each direction.

For 2D simulations, use one grid cell with periodic boundary conditions for all variables along the homogeneous direction. Initialize the velocity normal to that direction to zero and leave its forcing disabled. Two periodic cells are supported as well.

The admissible MPI process grids depend on the homogeneous direction:

| Homogeneous direction | Grid | `dims(1:2)` | Process-count limit |
|---|---|---|---|
| X | `1, Ny, Nz` | `1, P` | `P <= min(Ny,Nz)` |
| Y | `Nx, 1, Nz` | `1, 1` | one MPI rank |
| Z | `Nx, Ny, 1` | `P, 1` | `P <= min(Nx,Ny)` |

`dims(1:2) = 0, 0` selects these process grids automatically.

With `ng(3)=1`, use `is_poisson_dtdma = F`, and use a uniform Z grid.

Grid and timestep formulas remain three-dimensional. Since the spacing in a one-cell direction equals its domain length, choose that length at least as large as the largest spacing in the two retained directions. Together with zero normal velocity, this avoids an artificial timestep restriction from the homogeneous direction. See the supplied 2D tests and examples.

`gtype` and `gr` are the **grid stretching type** and **grid stretching parameter** that tweak the non-uniform grid in the third direction; zero `gr` implies no stretching. See `initgrid.f90` for more details. The following options are available for `gtype`:

* `1`: grid clustered towards both ends (default)
* `2`: grid clustered towards the lower end
* `3`: grid clustered towards the upper end
* `4`: grid clustered towards the middle

---

```fortran
cfl = 0.95, dtmax = 1.e5, dt_f = -1.
```

This line controls the simulation time step size.

The time step size is set to be equal to `min(cfl*dt_cfl,dtmax)` if `dt_f < 0`, and to `dt_f` otherwise. In the former case, the code prescribes the minimum value between `dtmax` and `cfl` times the maximum allowable time step `dt_cfl` (computed every `icheck` time steps; see below). `dtmax` is therefore used when a constant time step, smaller than `cfl*dt_cfl`, is required. If not, it should be set to a high value so that the time step is dynamically adjusted to `cfl*dt_cfl`. Finally, a constant time step size may be forced, irrespective of the temporal stability evaluation through `dt_f`.

---

```fortran
visci = 5640.
```

This line defines the inverse of the fluid viscosity, `visci`, meaning that the viscosity is `visc = visci**(-1)`. Note that, for a setup defined with unit reference length and velocity scales, `visci` has the same value as the flow Reynolds number.

---

```fortran
inivel = 'poi'
is_wallturb = T
```

These lines set the initial velocity field.

`inivel` **chooses the initial velocity field**. The following options are available:

* `zer`: zero velocity field
* `uni`: uniform velocity field equal to `uref`
* `cou`: plane Couette flow profile using the prescribed velocities at the normal walls
* `poi`: plane/duct Poiseuille flow profile with prescribed bulk velocity
* `tbl`: temporal boundary layer profile with wall velocity `uref`
* `pdc`: plane Poiseuille flow profile with constant pressure gradient
* `log`: logarithmic channel/duct profile with mean velocity `uref`
* `hcp`: half channel with plane Poiseuille profile and mean velocity `uref`
* `hcl`: half channel with logarithmic profile and mean velocity `uref`
* `hdc`: half plane Poiseuille flow profile with constant pressure gradient
* `tgv`: three-dimensional Taylor-Green vortex
* `tgv-2d-x`: two-dimensional Taylor-Green vortex in the Y–Z plane, with zero X velocity
* `tgv-2d-y`: two-dimensional Taylor-Green vortex in the Z–X plane, with zero Y velocity
* `tgv-2d-z`: two-dimensional Taylor-Green vortex in the X–Y plane, with zero Z velocity
* `ant`: three-dimensional Antuono vortex

The profile initializers (`zer`, `uni`, `cou`, `poi`, `tbl`, `iop`, `log`, `hcl`, `hcp`, `pdc`, `hdc`) accept `-x`, `-y`, or `-z` suffixes, for example `poi-y`. A bare name always means `-x`.

| Suffix | Flow direction | Main profile variation | Other transverse direction |
|---|---|---|---|
| `-x` | X | Z | Y |
| `-y` | Y | Z | X |
| `-z` | Z | X | Y |

Wall velocities, forcing and bulk targets are read from the corresponding physical entries of `bcvel`, `bforce`, `is_forced` and `velf`; these inputs and the grid are not reordered. Existing boundary-condition restrictions still apply, including homogeneous X/Y velocity boundaries with fully implicit diffusion.

`is_wallturb`, if true, **superimposes a high amplitude disturbance on the initial velocity field** that effectively triggers transition to turbulence in a wall-bounded shear flow.

See `initflow.f90` for more details. The subroutines in this file may be easily extended to accommodate other initial conditions.

---

```fortran
nstep = 100000, time_max = 100., tw_max = 0.1
stop_type(1:3) = T, F, F
restart = F, is_overwrite_save = T, nsaves_max = 0
```

These lines set the simulation termination criteria and whether the simulation should be restarted from a checkpoint file.

`nstep` is the **total number of time steps**.

`time_max` is the **maximum physical time**.

`tw_max` is the **maximum total simulation wall-clock time**.

`stop_type` sets which criteria for terminating the simulation are to be used (more than one can be selected, and at least one of them must be `T`)

* `stop_type(1)`, if true (`T`), the simulation will terminate after `nstep` time steps have been simulated
* `stop_type(2)`, if true (`T`), the simulation will terminate after `time_max` physical time units have been reached
* `stop_type(3)`, if true (`T`), the simulation will terminate after `tw_max` simulation wall-clock time (in hours) has been reached

`restart`, if true, **restarts the simulation** from a previously saved checkpoint, made of one file per field, `fld_<var>.bin` (e.g., `fld_u.bin`; `.h5` / `.bp` for the other supported backends), all from the same save.

`is_overwrite_save`, if true, overwrites the checkpoint files `fld_<var>.bin` at every save; if false, each checkpoint is saved to files `fld_???????_<var>.bin` (with `???????` denoting the time step number), and symbolic links `fld_<var>.bin` point to the last ones; to restart from another checkpoint, point the links to its files (e.g., `ln -sf fld_0000100_u.bin fld_u.bin`).

`nsaves_max`, if positive and `is_overwrite_save` is true, keeps instead the last `nsaves_max` checkpoints in rotating slots, `fld_????_<var>.bin` (with `????` denoting the slot number), with links `fld_<var>.bin` to the last one, and a log of the saves in `log_checkpoints.out`; a restarted run continues the rotation.

Finally, note that a checkpoint file will be saved before the simulation ends. Checkpoints are written to temporary files (e.g., `fld_u.tmp.bin`), renamed once complete, so that an interrupted save leaves the previous checkpoint intact (except with the ADIOS2 backend).

---

```fortran
icheck = 10, iout0d = 10, iout1d = 100, iout2d = 500, iout3d = 10000, isave = 5000
```

These lines set the frequency of time step checking and output:

* every `icheck` time steps **the new time step size** is computed according to the stability criterion and `cfl` (above), and the **velocity divergence is checked**: if it is too large or NaN, the simulation is aborted without saving a checkpoint (see also `is_mask_divergence_check` under `&other_options`)
* every `iout0d` time steps **history files with global scalar variables** are appended; currently the forcing pressure gradient and time step history are reported
* every `iout1d` time steps **1d profiles** are written (e.g. velocity and its moments) to a file
* every `iout2d` time steps **2d slices of a 3d scalar field** are written to a file
* every `iout3d` time steps **3d scalar fields** are written to a file
* every `isave`  time steps a **checkpoint file** is written (`fld_???????.bin`), and a symbolic link for the restart file, `fld.bin`, will point to this last save so that, by default, the last saved checkpoint file is used to restart the simulation

1d, 2d, and 3d outputs can be tweaked by modifying files `out?d.h90` and recompiling the source. See also `output.f90` for more details. _Set any of these variables to `0` to skip the corresponding operation._

```fortran
tout0d = 0., tout1d = 0., tout2d = 0., tout3d = 0., tsave = 0.
```

These optional entries of `&dns` set the same outputs in **physical time**: a positive period (default `0`) takes priority over the corresponding time-step interval above. An output is written at the end of the first time step that reaches a multiple of the period, at the actual time of that step (the time step is not adjusted).

---

```fortran
cbcvel(0:1,1:3,1) = 'P','P',  'P','P',  'D','D'
cbcvel(0:1,1:3,2) = 'P','P',  'P','P',  'D','D'
cbcvel(0:1,1:3,3) = 'P','P',  'P','P',  'D','D'
cbcpre(0:1,1:3)   = 'P','P',  'P','P',  'N','N'
bcvel(0:1,1:3,1) =  0.,0.,   0.,0.,   0.,0.
bcvel(0:1,1:3,2) =  0.,0.,   0.,0.,   0.,0.
bcvel(0:1,1:3,3) =  0.,0.,   0.,0.,   0.,0.
bcpre(0:1,1:3  ) =  0.,0.,   0.,0.,   0.,0.
```

These lines set the boundary conditions (BC).

The **type** (BC) for each field variable is set by a row of six characters, `X0 X1  Y0 Y1  Z0 Z1`, where:

* `X0` `X1` set the type of BC for the field variable at the **lower** and **upper** boundaries in `x`
* `Y0` `Y1` set the type of BC for the field variable at the **lower** and **upper** boundaries in `y`
* `Z0` `Z1` set the type of BC for the field variable at the **lower** and **upper** boundaries in `z`

The four rows correspond to the three velocity components, and pressure, i.e. `u`, `v`, `w`, and `p`.

The following options are available:

* `P` periodic
* `D` Dirichlet
* `N` Neumann

The **last four rows** follow the same logic, but now for the BC **values** (dummy for a periodic direction).

---

```fortran
bforce(1:3) = 0., 0., 0.
is_forced(1:3) = T, F, F
velf(1:3) = 1., 0., 0.
```

These lines set the flow forcing.

`bforce` is a constant **body force density term** in the direction in question (e.g., the negative of a constant pressure gradient) that can be added to the right-hand side of the momentum equation. The three values correspond to the three domain directions.

`is_forced`, if true in the direction in question, **forces the flow** with a pressure gradient that balances the total wall shear (e.g., for a pressure-driven channel with zero net acceleration/constant bulk velocity). The three boolean values correspond to the three domain directions.

`velf` is the **target bulk velocity** in the direction in question (where `is_forced` is true). The three values correspond to the three domain directions.

By default, the forcing restores the bulk velocity to `velf` at every Runge-Kutta substage, from a volume average of the velocity. For wall-bounded flows, the optional entry of `&dns`

```fortran
is_bulk_forcing_wall_shear = F
```

if true, forces the flow instead with a pressure gradient that balances **exactly the wall shear** over each substage, which avoids the round-off error of the volume average in the reported pressure gradient. The bulk velocity is then conserved from the initial condition.

---

```fortran
dims(1:2) = 2, 2, ipencil_axis = 1
```

This line sets the domain decomposition and orientation of the computational subdomains.

`dims` is the **processor grid**, the number of domain partitions along the first and second decomposed directions (which depend on the selected default pencil orientation). `dims(1)*dims(2)` corresponds therefore to the total number of computational subdomains. Setting `dims(:) = [0,0]` will trigger a runtime autotuning step to find the processor grid that minimizes transpose times. Note, however, that other components of the algorithm (e.g., collective I/O) may also be affected by the choice of processor grid.

`ipencil_axis` sets the **orientation of the computational subdomains** (or pencils), being one of `[1,2,3]` for `[X,Y,Z]`-aligned pencils. X-aligned is the default if this option is not set, and should be optimal for all cases except for Z-implicit diffusion, where Z-pencils are recommended if `dims(2) > 1` in the input file; see the description of the `&numerics` namelist below.

# About the `&cudecomp` namelist under `input.nml`

In addition to the `&dns` namelist in the input file, there is an **optional** namelist to set some runtime configurations for the *cuDecomp* library. Consider the following `&cudecomp` namelist, which corresponds to the default options in case the file is not provided:

```fortran
&cudecomp
cudecomp_t_comm_backend = 0, cudecomp_is_t_enable_nccl = T, cudecomp_is_t_enable_nvshmem = T
cudecomp_h_comm_backend = 0, cudecomp_is_h_enable_nccl = T, cudecomp_is_h_enable_nvshmem = T
```

The first line sets the configuration for the transpose communication backend autotuning. Here `cudecomp_t_comm_backend` can be one of:

* `1` -> `CUDECOMP_TRANSPOSE_COMM_MPI_P2P`
* `2` -> `CUDECOMP_TRANSPOSE_COMM_MPI_P2P_PL`
* `3` -> `CUDECOMP_TRANSPOSE_COMM_MPI_A2A`
* `4` -> `CUDECOMP_TRANSPOSE_COMM_NCCL`
* `5` -> `CUDECOMP_TRANSPOSE_COMM_NCCL_PL`
* `6` -> `CUDECOMP_TRANSPOSE_COMM_NVSHMEM`
* `7` -> `CUDECOMP_TRANSPOSE_COMM_NVSHMEM_PL`
* `8` -> `CUDECOMP_TRANSPOSE_COMM_NVSHMEM_SM`
* any other value -> enable runtime transpose backend autotuning

The other two boolean values, enable/disable the NCCL (`cudecomp_is_t_enable_nccl`) and NVSHMEM (`cudecomp_is_t_enable_nvshmem`) options for *transpose* communication backend autotuning.

The second line is analogous to the first one, but for halo communication backend autotuning. Here `cudecomp_h_comm_backend` can be one of:

* `1` -> `CUDECOMP_HALO_COMM_MPI`
* `2` -> `CUDECOMP_HALO_COMM_MPI_BLOCKING`
* `3` -> `CUDECOMP_HALO_COMM_NCCL`
* `4` -> `CUDECOMP_HALO_COMM_NVSHMEM`
* `5` -> `CUDECOMP_HALO_COMM_NVSHMEM_BLOCKING`
* any other value -> enable runtime halo backend autotuning

The other two boolean values, enable/disable the NCCL (`cudecomp_is_h_enable_nccl`) and NVSHMEM (`cudecomp_is_h_enable_nvshmem`) options for *halo* communication backend autotuning.

Finally, it is worth recalling that passing `dims(1:2) = [0,0]` under `&dns` will trigger the *processor grid* autotuning, so there is no need to provide that option in the `&cudecomp` namelist.

# About the `&scalar` namelist under `input.nml`

This namelist is **optional** and defines the parameters needed to solve the transport equations associated with an arbitrary number of scalars.

The **number of scalars** `nscal` has to be set in the `&dns` namelist, e.g., for a single scalar:
```fortran
&dns
! (...)
nscal = 1
\
```
The default value of `nscal` is zero.

---

The following example namelist defines the parameters needed for the differentially heated cavity case that may be found under `examples/`.
```fortran
&scalar
alphai(1)              = 842.61498
beta                   = 1
iniscal(1)             = 'dhc'
cbcscal(0:1,1:3,1)     = 'D'  ,'D' ,  'P','P',  'N','N'
bcscal(0:1,1:3,1)      =  -0.5,0.5 ,   0.,0. ,   0.,0.
ssource(1)             = 0.
is_sforced(1)          = F
scalf(1)               = 0.
is_boussinesq_buoyancy = T
/
```

---

```fortran
alphai(1)        = 842.61498
beta             = 1
```
These lines define the **inverse of the diffusivity** `alphai` of the scalar(s) and, in this case, the **thermal expansion coefficient** `beta`.

`alphai` is an array with size `nscal`. To define several scalars, the inverse diffusivities can be defined as:
```fortran
alphai(:)        = alphai_1, alphai_2, alphai_3, ..., alphai_nscal
```

---

```fortran
iniscal(1)       = 'dhc'
```
This line sets the **initial scalar field(s)**. `iniscal` is an array with size `nscal`. The following options are available:
* `zer`: uniform scalar field equal to zero
* `uni`: uniform scalar field equal to `sref`
* `cou`: linearly varying scalar field from bottom (`z = 0`) to top   (`z = l(3)`)
* `dhc`: linearly varying scalar field from left   (`x = 0`) to right (`x = l(1)`)
* `tbl`: temporal boundary layer profile with scalar bc `sref` at the bottom wall

---

```fortran
cbcscal(0:1,1:3,1) = 'D'  ,'D' ,  'P','P',  'N','N'
bcscal(0:1,1:3,1)  =  -0.5,0.5 ,   0.,0. ,   0.,0.
```
These lines set the **boundary conditions** for each scalar, just like the velocity components. The last dimension corresponds to the scalar index.

---

```fortran
ssource(1)       = 0.
is_sforced(1)    = F
scalf(1)         = 0.
```
These lines set the **scalar forcing**.

`ssource` is an array of size `nscal` defining a **uniform volumetric source term** added to the righ-hand-side of each scalar equation (analogous to `source` in momentum).

`is_sforced` is a logical array of size `nscal` that **triggers the bulk forcing** of the corresponding scalar field (analogous to `is_forced` in momentum).

`scalf` is an array of size `nscal` defining **the target bulk mean** for each scalar (where `is_sforced` is true; analogous to `velf` in momentum).

---

**Buoyancy effects**

The input value `beta` above is the thermal expansion coefficient that relates density to temperature in the so-called _Boussinesq approximation_, thereby triggering buoyancy-induced momentum transport. Its default value is zero. When buoyancy is activated, **the first scalar is always associated with the temperature difference**. Moreover, in that case, the value for the **gravitational acceleration vector** `gacc` should be provided in the `&dns` namelist:
```fortran
&dns
! (...)
gacc(1:3) = 0., 0., -1.
nscal = 1
/
```
which, in this example, defines a negative gravitational acceleration along `z` with unit magnitude. Its default value is `[0., 0., 0.]`.

Finally, **activate the buoyancy term** with `is_boussinesq_buoyancy = T` in the `&scalar` namelist.

# About the `&scalar_sources` namelist under `input.nml`

This optional namelist defines **localized sources** of the transported scalars, e.g., the release of a pollutant at street level. It requires `nscal > 0`.

```fortran
&scalar_sources
nsources = 2
src_iscal(1) = 1, src_boxes(:,1) = 0.,4.,  1.4,1.6,  0.,0.1, src_rate(1) = 1.
src_iscal(2) = 1, src_boxes(:,2) = 1.,1.2, 3.0,3.2,  0.,0.1, src_rate(2) = 0.5
/
```

`nsources` is the number of sources (zero by default). Source `i` releases the scalar with index `src_iscal(i)` in the grid cells whose centers fall inside the box with extents `src_boxes(:,i)`, ordered as `x0, x1, y0, y1, z0, z1`. `src_rate(i)` is the **total rate of release** (amount of scalar per unit time), which is distributed uniformly over the volume of those cells, excluding the ones inside obstacles; the amount released therefore does not depend on how well the grid resolves the box.

A source acts in one of three ways, selected by `src_type(i)`:

* `'rate'` (default): release at a constant total rate, as described above;
* `'relax'`: the scalar is **relaxed towards the value** `src_value(i)` in the fluid cells of the box, with the time scale `src_tau(i)`, i.e., $\mathrm{d}s/\mathrm{d}t = -(s-s_0)/\tau$ is added to the transport equation and integrated exactly over each substep; with `src_tau(i) = 0` (default) the scalar is held at that value. A box that spans a cross-section of a periodic domain, with `src_value(i) = 0`, **removes a plume before it re-enters the domain** through the periodic boundaries, without changing the flow. Since the scalar is advected with central differences, a few adjacent boxes with a decreasing time scale, so that the scalar decays over several grid cells, avoid grid-scale oscillations upstream of the box;
* `'wall'`: the scalar is **held at the value** `src_value(i)` **on the part of the lower wall** ($z=0$) under the box (the extents along `z` are not used), overriding there the boundary condition prescribed in the `&scalar` namelist. This represents a surface that releases the scalar at a fixed concentration, or a heated patch of the ground. It requires a non-periodic `z` direction and explicit diffusion.

```fortran
&scalar_sources
nsources = 2
src_iscal(1) = 1, src_type(1) = 'wall' , src_boxes(:,1) = 2.,6., 2.,6., 0.,0., src_value(1) = 1.
src_iscal(2) = 1, src_type(2) = 'relax', src_boxes(:,2) = 0.,1., 0.,8., 0.,4., src_value(2) = 0., src_tau(2) = 0.02
/
```

See `examples/urban_cubes_area_source` for the dispersion from a ground-level area source in a staggered array of cubes of Boppana *et al.*, *Boundary-Layer Meteorol.* 135, 433-454 (2010), which uses both.

# About the `&obstacles` namelist under `input.nml`

This optional namelist adds **solid obstacles** to the flow, e.g., to simulate the flow over an array of buildings. The values below are the default ones, in case the namelist is not specified in the input file.

```fortran
&obstacles
is_obstacles = F
obst_type = 'cubes'
obst_h = 1., obst_n(1:2) = 2, 2, obst_layout = 'staggered'
obst_niter = 1
/
```

`is_obstacles`, if `.true.`, enables the obstacles, and `obst_type` selects **how the geometry is prescribed**:

* `'cubes'`: an array of cubes of side `obst_h` on the lower wall, with `obst_n(1)` rows along `x` and `obst_n(2)` cubes per row. `obst_layout` is either `'aligned'` or `'staggered'`; in the latter case every second row is shifted by half a pitch along `y`, and `obst_n(1)` must be even.
* `'boxes'`: a list of `obst_nboxes` boxes, each prescribed by its lower and upper bounds along `x`, `y`, and `z`:
  ```fortran
  obst_type = 'boxes', obst_nboxes = 2
  obst_boxes(1:6,1) = 0.5,1.5, 0.5,1.5, 0.,1.
  obst_boxes(1:6,2) = 2.5,3.5, 2.5,3.5, 0.,2.
  ```
  A box may straddle a periodic boundary (e.g., `3.5,4.5` along `x` in a domain with `l(1) = 4.`).
* `'file'`: a map of building heights, read from the raw binary file `obst_file` (default `'obstacles.bin'`). The file contains `ng(1)*ng(2)` double-precision values, the heights at the cell centers, with `x` the fastest-varying index.

**The geometry is aligned with the grid**: a grid cell is solid if its center is inside an obstacle, and there are no cut cells. Obstacle faces that do not coincide with grid cell faces are therefore snapped to the nearest ones; the code warns when the volume of the boxes on the grid differs from the nominal one.

The velocity is set to zero at the faces of the solid cells before the pressure projection, and the no-slip condition for the velocity components that are tangential to an obstacle surface is imposed at the surface, with second-order accuracy. The Poisson equation is still solved over the whole domain with the FFT-based solver. The velocity field is therefore divergence-free, but a small residual velocity remains at the solid faces, which decreases with the time step. It is reported as `Maximum velocity at the solid nodes` every `icheck` time steps, and can be reduced by repeating the pressure projection **`obst_niter`** times per Runge-Kutta substep, at the cost of one extra Poisson solve per repetition.

Some remarks:

* obstacles require explicit diffusion (`is_impdiff = F`), and are not compatible with `is_bulk_forcing_wall_shear = T`;
* a prescribed bulk velocity (`is_forced` and `velf`) is the *superficial* velocity, i.e., the flow rate over the whole cross section, solid cells included;
* the file `data/obstacles.out` is written every `iout0d` time steps or `tout0d` time units, with the time, the maximum residual velocity at the solid faces, and the three components of the pressure force, of the viscous force (or modeled wall shear stress), and of the total force that the fluid exerts on the obstacles, per unit area of the `x`-`y` plane. The total force also includes the momentum that is advected into the solid faces at the edges of the obstacles, a discretization error of this approach that the first two do not account for;
* plane-averaged profiles (`out1d`) are averaged over the whole plane, with the velocity inside the obstacles counting as zero;
* run-time averages suited for flows over obstacles are enabled in the `&statistics` namelist, described below;
* the faces of the solid cells are impermeable to the transported scalars (zero advective and diffusive flux), so a scalar is conserved in the fluid and keeps its initial value inside the obstacles.

See `examples/urban_cubes` for the staggered array of cubes of Coceal *et al.*, *Boundary-Layer Meteorol.* 121, 491-519 (2006).

# About the `&les` namelist under `input.nml`

This optional namelist enables **large-eddy simulations** with an eddy-viscosity subgrid-scale (SGS) model. The values below are the default ones, in case the namelist is not specified in the input file.

```fortran
&les
is_les = F, sgs_model = 'wale', sgs_coeff = -1.
sgs_prt = 0.7
/
```

`is_les`, if `.true.`, adds the divergence of the SGS stress, $\tau_{ij} = \nu_t\left(\partial_j u_i + \partial_i u_j\right)$, to the momentum equations. `sgs_model` selects the **closure for the eddy viscosity** $\nu_t$, and `sgs_coeff` its coefficient; a negative value selects the default one of the model:

* `'wale'`: WALE model of Nicoud & Ducros, *Flow Turbul. Combust.* 62, 183-200 (1999); default coefficient `0.325`;
* `'vreman'`: model of Vreman, *Phys. Fluids* 16, 3670-3681 (2004); default coefficient `0.07`;
* `'smagorinsky'`: Smagorinsky model, without any wall damping and therefore not suited for wall-bounded flows; default coefficient `0.1`;
* `'constant'`: uniform eddy viscosity equal to `sgs_coeff`, for testing purposes.

The WALE and Vreman models vanish in laminar shear flows and near no-slip walls without a damping function. The eddy viscosity is set to zero at no-slip walls and at the surface of obstacles, so the wall shear stress there remains purely molecular, and the near-wall region must be resolved unless a wall model is used (see the `&wall_model` namelist below).

Some remarks:

* the SGS term is integrated explicitly in time, also with implicit molecular diffusion, and the time step restriction accounts for the eddy viscosity;
* the maximum eddy viscosity, normalized by the molecular one, is reported every `icheck` time steps;
* the transported scalars gain the divergence of the SGS flux $(\nu_t/Pr_t)\,\partial_i s$, with `sgs_prt` the **turbulent Prandtl (or Schmidt) number** $Pr_t$.

# About the `&wall_model` namelist under `input.nml`

This optional namelist enables a **wall model** for large-eddy simulations that do not resolve the near-wall region. The values below are the default ones, in case the namelist is not specified in the input file.

```fortran
&wall_model
is_wall_model = F
wm_type = 'rough', wm_z0 = 1.e-4
wm_kappa = 0.41, wm_b = 5.2
is_wm_wall(0:1) = F, F
/
```

`is_wall_model`, if `.true.`, computes the wall shear stress from the logarithmic law of the wall, using the tangential velocity at the first grid node off the wall, half a grid cell away from it. `wm_type` selects the **law of the wall**:

* `'rough'`: fully rough wall with roughness length `wm_z0`, $|u_t|/u_\tau = \ln(d/z_0)/\kappa$; the first grid node must be well above `wm_z0`;
* `'smooth'`: smooth wall, $|u_t|/u_\tau = \ln(d\,u_\tau/\nu)/\kappa + B$, solved iteratively for the friction velocity.

`wm_kappa` and `wm_b` are the von Kármán constant $\kappa$ and the intercept $B$.

The modeled stress is applied at **the surface of the obstacles**, if there are any (see the `&obstacles` namelist), and at **the lower and/or upper domain walls along `z`** selected with `is_wm_wall(0:1)`. At a modeled domain wall, zero-gradient boundary conditions (`'N'`) must be prescribed for the two tangential velocity components, and a Dirichlet one (`'D'`) for the wall-normal component: the regular discretization then yields no shear stress at the wall, and the modeled one is added as a source term in the first grid cell.

The file `data/wall_model.out` is written every `iout0d` time steps or `tout0d` time units, with the time and the three components of the modeled force on the obstacles and on the modeled domain walls, per unit area of the `x`-`y` plane.

The wall model requires explicit diffusion (`is_impdiff = F`).

# About the `&statistics` namelist under `input.nml`

This optional namelist enables the computation of **run-time averages**. The values below are the default ones, in case the namelist is not specified in the input file.

```fortran
&statistics
is_stats = F, istats = 10, tstats = 0.
/
```

`is_stats`, if `.true.`, samples the flow every `istats` time steps, from the physical time `tstats` onward, and accumulates the time averages of the three velocity components, the pressure, and the six products of velocity components. All quantities are interpolated to the cell centers, and the averages are kept as **three-dimensional fields**, at the cost of ten additional arrays.

The averages are written to `data/stats_<name>.<ext>` (`<name>` being `u`, `v`, `w`, `p`, `uu`, `vv`, `ww`, `uv`, `uw`, or `vw`, and, for each transported scalar with index `NNN`, `s_NNN`, `ss_NNN`, `us_NNN`, `vs_NNN`, and `ws_NNN`) every time a checkpoint is saved; these files have the same format as a checkpoint file, with the number of samples in place of the time step number. When restarting a simulation, the averaging continues from these files if they exist in the `data/` folder, and starts from scratch otherwise.

Keeping the averages in three dimensions allows for splitting the momentum flux into its Reynolds and dispersive parts in flows that are not homogeneous along the directions of a plane, such as the flow over obstacles. The script `utils/other_utilities/plane_averaged_stats/stats_profiles.py` computes the corresponding plane-averaged profiles along `z`.

# About the `&numerics` namelist under `input.nml`

This namelist defines parameters related to the numerical discretization and computational method. The values below are the default ones, in case the namelist is not specified in the input file.

```fortran
&numerics
is_impdiff = F, is_impdiff_1d = F
is_poisson_dtdma = F
/
```

In these lines, `is_impdiff` and `is_impdiff_1d` enable the (semi-) **implicit temporal integration of diffusion terms**:

* `is_impdiff`, if `.true.`, the diffusion term of the Navier-Stokes and scalar equations is integrated in time implicitly, which may improve the stability of the numerical algorithm for viscous-dominated flows.
* `is_impdiff_1d` is similar to `is_impdiff`, but with implicit diffusion *only* along Z, which may be advantageous when the grid along Z is much finer than along the other directions; *for optimal parallel performance, the domain should not be decomposed along Z* (`ipencil_axis=3`, or `ipencil_axis = 1/2` with `dims(2) = 1`)

Finally, `is_poisson_dtdma`, if `.true.`, solves the Poisson/Helmholtz equations along Z with a distributed tridiagonal matrix algorithm (DTDMA). This approach may result in major gains in scalability for pencil-distributed simulations at scale, on many GPUs.

# About the `&other_options` namelist under `input.nml`

This namelist defines other parameters related to the monitoring, debugging, or benchmarking of a computation. The values below are the default ones, in case the namelist is not specified in the input file.

```fortran
&other_options
is_debug = T, is_timing = T
is_mask_divergence_check = F
/
```

In these lines, `is_debug` performs some **sanity checks for debugging purposes** that do not introduce computational overhead, and `is_timing` reports the wall-clock time per step.

Finally, `is_mask_divergence_check`, if true, skips the threshold test of the **velocity divergence check** performed every `icheck` time steps: by default, the simulation is aborted when the maximum divergence exceeds a small, precision-dependent threshold, which may be smaller than the round-off divergence of very large grids in single precision. A NaN in the velocity field always aborts the simulation, regardless of this option.

Note: other parameters for `&numerics` and `&other_options` are not exposed here, as they are meant for very specific, advanced use or developers. They can be found in `param.f90`.

This optional namelist selects the **I/O backend** used for checkpointing and field output.

# About the `&io` namelist under `input.nml`

```fortran
&io
io_backend = 'mpiio'
/
```

The following options are currently available for `io_backend`:

* `mpiio`: raw binary output based on MPI-I/O (default)
* `hdf5`: HDF5 output for checkpoint and visualization files (requires building with `USE_HDF5=1`)
* `adios2`: ADIOS2 output for checkpoint and visualization files (requires building with `USE_ADIOS2=1`)

If `&io` is not provided, *CaNS* defaults to `io_backend = 'mpiio'`. Note also that selecting `hdf5` or `adios2` requires compiling the code with support for the corresponding library; otherwise, *CaNS* falls back to `mpiio` with a warning at runtime.
