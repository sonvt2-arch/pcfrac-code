r"""
Solver: Phase-field fracture/fatigue
====================================

This module provides a solver for phase-field fracture and fatigue simulations
using the Finite Element Method (FEM).

This module implements the solver for the phase-field fracture
problem presented in ::footcite:t:`phase_field_Miehe2010`.

.. footbibliography::

"""

# Libraries ############################################################
########################################################################
import os
import time
import dolfinx
import ufl
from mpi4py import MPI
import numpy as np

from phasefieldx.files import prepare_simulation, append_results_to_file
from phasefieldx.Logger.library_versions import set_logger, log_system_info, log_library_versions, log_end_analysis, log_model_information, log_header


from phasefieldx.Materials.elastic_isotropic import epsilon
from phasefieldx.Reactions import calculate_reaction_forces


from phasefieldx.Element.Phase_Field_Fracture.g_degradation_functions import dg, g
from phasefieldx.Element.Phase_Field_Fracture.split_energy_stress_tangent_functions import (psi_a, psi_b, sigma_a,
                                                                                            sigma_b)
from phasefieldx.Element.Phase_Field_Fracture.fatigue_degradation_functions import fatigue_degradation

from phasefieldx.Element.Phase_Field.geometric_crack import geometric_crack_function_derivative, geometric_crack_coefficient
from phasefieldx.Element.Phase_Field.energy import calculate_crack_surface_energy
from phasefieldx.Element.Phase_Field_Fracture.energy import compute_total_energies

from phasefieldx.Math.projection import project
from phasefieldx.errors_functions import eval_error_L2, eval_error_L2_normalized
from phasefieldx.files import prepare_simulation


def solve(Data,
          msh,
          final_time,
          V_u,
          V_Φ,
          bc_list_u=[],
          bc_list_phi=[],
          update_boundary_conditions=None,
          f_list_u=None,
          T_list_u=None,
          update_loading=None,
          ds_bound=None,
          dt=1.0,
          path=None,
          bcs_list_u_names=None,
          min_stagger_iter=2,
          max_stagger_iter=10000,
          stagger_error_tol=1e-8):
    """
    Solve the phase-field fracture and fatigue problem.

    Parameters
    ----------
    Data : object
        An object containing the simulation parameters and settings.
    msh : dolfinx.mesh
        The computational mesh for the simulation.
    final_time : float
        The final simulation time.
    V_u : dolfinx.FunctionSpace
        The function space for the displacement field.
    V_Φ : dolfinx.FunctionSpace
        The function space for the phase-field.
    bc_list_u : list of dolfinx.DirichletBC, optional
        List of Dirichlet boundary conditions for the displacement field.
    bc_list_phi : list of dolfinx.DirichletBC, optional
        List of Dirichlet boundary conditions for the phase-field.
    update_boundary_conditions : callable, optional
        A function to update boundary conditions dynamically.
    f_list_u : list, optional
        List of body forces.
    T_list_u : list of tuple, optional
        List of tuples containing traction forces and corresponding measures.
    update_loading : callable, optional
        A function to update loading conditions dynamically.
    ds_bound : numpy.ndarray, optional
        Array of boundary measures for calculating reaction forces.
    dt : float, optional
        Time step size.
    path : str, optional
        Directory path for saving simulation results. Defaults to current working directory.
    min_stagger_iter: int
        Minimum stagger iterations for numerical simulations.
    max_stagger_iter: int
        Maximum stagger iterations for numerical simulations.
    stagger_error_tol: float
        Tolerance for stagger error in simulations.

    Returns
    -------
    None
    """
    case = 'AT2'
    # Get MPI communicator info
    comm = msh.comm
    rank = comm.Get_rank()
    
    if path is None:
        path = os.getcwd()

    # Common - Only rank 0 handles file operations
    ######################################################################
    result_folder_name = Data.results_folder_name
   
    if rank == 0:
        prepare_simulation(path, result_folder_name)
        logger = set_logger(result_folder_name)
        log_header(logger)
        log_system_info(logger)  # log system information
        log_library_versions(logger)  # log Library versions
        Data.save_log_info(logger)  # log Simulation input data
        Data.save_parameters_to_csv(os.path.join(result_folder_name, "parameters.input"))
        log_model_information(msh, logger)
        logger.info("========== Stagger settings ===========")
        logger.info(f"  minimum stagger iterations: {min_stagger_iter}")
        logger.info(f"  maximum stagger iterations: {max_stagger_iter}")
        logger.info(f"  stagger error tolerance: {stagger_error_tol}")
    else:
        logger = None

    # Synchronize all processes
    comm.Barrier()

    # Dolfinx cpp logger - all processes
    dolfinx.log.set_log_level(dolfinx.log.LogLevel.INFO)
    if rank == 0:
        dolfinx.cpp.log.set_output_file(
            os.path.join(result_folder_name, "dolfinx.log"))

        if bcs_list_u_names is None:
            bcs_list_u_names = [f"bc_u_{i}" for i in range(len(bc_list_u))]
       
    # Formulation ##########################################################
    ########################################################################

    # Displacement ------------------------
    u_new = dolfinx.fem.Function(V_u, name="u")
    u_old = dolfinx.fem.Function(V_u, name="u_old")
    δu = ufl.TestFunction(V_u)

    # Phase-field -------------------------
    Φ_new = dolfinx.fem.Function(V_Φ, name="phi")
    Φ_old = dolfinx.fem.Function(V_Φ, name="phi_old")
    δΦ = ufl.TestFunction(V_Φ)

    # History------------------------------
    # 12Q: vong 12-Q (pcfrac-code): PFX_H=dg0 dat H, V_c, V_n tren DG0 va noi suy psi_a tai tam o (thay project).
    # 12Q: PFX_H=goc (mac dinh) giu nguyen tung lenh cua ban 0.4.1.
    _H12Q = os.environ.get("PFX_H", "goc")  # 12Q:
    assert _H12Q in ("goc", "dg0", "nmax", "nmean")  # 12Q: + 13T: nmax / nmean
    _VH12Q = dolfinx.fem.functionspace(msh, ("DG", 0)) if _H12Q == "dg0" else V_Φ  # 12Q:
    H = dolfinx.fem.Function(_VH12Q, name="H")  # 12Q: was V_Φ
    V_c = dolfinx.fem.Function(_VH12Q, name="V_c")  # 12Q: was V_Φ
    V_n = dolfinx.fem.Function(_VH12Q, name="V_n")  # 12Q: was V_Φ
    if _H12Q == "dg0":  # 12Q:
        _psi12Q = dolfinx.fem.Expression(psi_a(u_new, Data), _VH12Q.element.interpolation_points)  # 12Q: tam o
    # 13T: vong 13-T (pcfrac-code): PFX_H=nmax|nmean = dinh nghia cg1nmax/cg1nmean cua code/benchmark_A.py:
    # 13T: moi o SO HUU danh gia psi_a tai cac nut cua no (diem noi suy cua V_Phi), roi o moi nut lay MAX
    # 13T: (nmax) hoac TRUNG BINH SO HOC (nmean) qua moi o chua nut; H = max(V_c, V_n) tai nut (Q1, nhu goc).
    # 13T: song song: gop phan nut ghost ve nhan so huu (max: alltoall; mean: scatter_reverse cong).
    if _H12Q in ("nmax", "nmean"):  # 13T:
        from dolfinx import la as _la13T  # 13T:
        _ip13T = V_Φ.element.interpolation_points  # 13T:
        _ip13T = _ip13T() if callable(_ip13T) else _ip13T  # 13T:
        _psi13T = dolfinx.fem.Expression(psi_a(u_new, Data), _ip13T)  # 13T:
        _nc13T = msh.topology.index_map(msh.topology.dim).size_local  # 13T:
        _cl13T = np.arange(_nc13T, dtype=np.int32)  # 13T:
        _dl13T = np.asarray(V_Φ.dofmap.list)[:_nc13T]  # 13T:
        _im13T = V_Φ.dofmap.index_map  # 13T:
        _no13T = _im13T.size_local  # 13T:
        _l013T = _im13T.local_range[0]  # 13T:
        _gh13T = np.asarray(_im13T.ghosts, dtype=np.int64)  # 13T:
        _ow13T = np.asarray(_im13T.owners, dtype=np.int64)  # 13T:
        _gs13T = [np.nonzero(_ow13T == r)[0] for r in range(comm.Get_size())]  # 13T:
        _ct13T = dolfinx.fem.Function(V_Φ)  # 13T: so o chua moi nut
        _ct13T.x.array[:] = 0.0  # 13T:
        np.add.at(_ct13T.x.array, _dl13T.ravel(), 1.0)  # 13T:
        _ct13T.x.scatter_reverse(_la13T.InsertMode.add)  # 13T:
        _ct13T.x.scatter_forward()  # 13T:

    def _psi_nut13T():  # 13T: psi_a vao V_c theo nmax / nmean
        v = np.asarray(_psi13T.eval(msh, _cl13T)).reshape(_nc13T, -1)  # 13T:
        if v.shape != _dl13T.shape:  # 13T:
            raise SystemExit(f"13T: so diem {v.shape} khac dofmap {_dl13T.shape}")  # 13T:
        if _H12Q == "nmax":  # 13T:
            a = np.full(len(V_c.x.array), -np.inf)  # 13T:
            np.maximum.at(a, _dl13T.ravel(), v.ravel())  # 13T:
            gv = a[_no13T:]  # 13T:
            nhan = comm.alltoall([(_gh13T[_gs13T[r]], gv[_gs13T[r]]) for r in range(comm.Get_size())])  # 13T:
            loc = a[:_no13T]  # 13T:
            for gi, gval in nhan:  # 13T:
                if len(gi):  # 13T:
                    np.maximum.at(loc, (gi - _l013T).astype(np.int64), gval)  # 13T:
            V_c.x.array[:_no13T] = np.where(np.isfinite(loc), loc, 0.0)  # 13T:
        else:  # 13T:
            V_c.x.array[:] = 0.0  # 13T:
            np.add.at(V_c.x.array, _dl13T.ravel(), v.ravel())  # 13T:
            V_c.x.scatter_reverse(_la13T.InsertMode.add)  # 13T:
            V_c.x.array[:_no13T] /= _ct13T.x.array[:_no13T]  # 13T:
        V_c.x.scatter_forward()  # 13T:

    # Fatigue------------------------------
    if Data.fatigue:
        Fatigue = dolfinx.fem.Function(V_Φ, name="fatigue")

        alpha_c = dolfinx.fem.Function(V_Φ, name="alpha_c")
        alpha_n = dolfinx.fem.Function(V_Φ, name="alpha_n")
        alpha_cum_bar_c = dolfinx.fem.Function(V_Φ, name="alpha_cum_bar_c")
        alpha_cum_bar_n = dolfinx.fem.Function(V_Φ, name="alpha_cum_bar_n")
        delta_alpha = dolfinx.fem.Function(V_Φ, name="delta_alpha")

    # Displacement -----------------------------------------------------------
    F_u = ufl.inner((g(Φ_new, Data.degradation_function) + Data.k) *
                    sigma_a(u_new, Data) + sigma_b(u_new, Data), epsilon(δu)) * ufl.dx
    #F_u_form = dolfinx.fem.form(F_u)
    F_u_form = dolfinx.fem.form(ufl.inner((g(Φ_new, Data.degradation_function) + Data.k) *
                    sigma_a(u_new, Data) + sigma_b(u_new, Data), epsilon(δu)) * ufl.dx)
    # External forces --------------------------------------------------------
    if T_list_u is not None:
        L = ufl.inner(T_list_u[0][0], δu) * T_list_u[0][1]
        for i in range(1, len(T_list_u)):
            L += ufl.inner(T_list_u[i][0], δu) * T_list_u[i][1]

        F_u -= L

    J_u = ufl.derivative(F_u, u_new)
    J_u_form = dolfinx.fem.form(J_u)
    petsc_options_u = {
        "ksp_type": "preonly",
        "pc_type": "lu",
        "pc_factor_mat_solver_type": "mumps",
        "snes_linesearch_type": "none",
        "snes_max_it": 50000,
        "snes_rtol": 1e-8,
        "snes_atol": 1e-9,
    }

    problem_u = dolfinx.fem.petsc.NonlinearProblem(
        F_u,
        u_new,
        bcs=bc_list_u,
        J=J_u,
        petsc_options=petsc_options_u,
        petsc_options_prefix="elasticity",
    )
    snes_u = problem_u.solver

    if rank == 0 and logger:
        logger.info(" SNES Settings u:")
        for key, value in petsc_options_u.items():
            logger.info(f"   {key}: {value}")

    # Phase-field ------------------------------------------------------------
    F_phi = dg(Φ_new, Data.degradation_function) * H * δΦ * ufl.dx
    c0 = geometric_crack_coefficient(case)
    
    if Data.fatigue:
        F_phi += Fatigue * Data.Gc * (1 / Data.l * ufl.inner(Φ_new, δΦ) + Data.l *
                                      ufl.inner(ufl.grad(Φ_new), ufl.grad(δΦ))) * ufl.dx
    else:
        F_phi += Data.Gc*(1.0/(c0*Data.l)*geometric_crack_function_derivative(Φ_new, case)*δΦ + Data.l * 2/c0*ufl.inner(ufl.grad(Φ_new), ufl.grad(δΦ)))*ufl.dx

    J_phi = ufl.derivative(F_phi, Φ_new)
    problem_phi = dolfinx.fem.petsc.NewtonSolverNonlinearProblem(
        F_phi, Φ_new, bcs=bc_list_phi, J=J_phi)

    petsc_options_phi = {
        "ksp_type": "preonly",
        "pc_type": "lu",
        "pc_factor_mat_solver_type": "mumps",
        "snes_linesearch_type": "none",
        "snes_max_it": 50000,
        "snes_rtol": 1e-8,
        "snes_atol": 1e-9,
    }

    problem_phi = dolfinx.fem.petsc.NonlinearProblem(
        F_phi,
        Φ_new,
        bcs=bc_list_phi,
        J=J_phi,
        petsc_options=petsc_options_phi,
        petsc_options_prefix="phase_field",
    )
    snes_phi = problem_phi.solver

    if rank == 0 and logger:
        logger.info(" SNES Settings phi:")
        for key, value in petsc_options_phi.items():
            logger.info(f"   {key}: {value}")

    # Solve ################################################################
    ########################################################################
    start = time.perf_counter()
    if rank == 0 and logger:
        logger.info(f" start time: {start}")

    # Paraview files - DOLFINx handles parallel I/O automatically
    if Data.save_solution_xdmf:
        paraview_solution_folder_name_xdmf = os.path.join(
            result_folder_name, "paraview-solutions_xdmf")
        xdmf_phi = dolfinx.io.XDMFFile(msh.comm, os.path.join(
            paraview_solution_folder_name_xdmf, "phi.xdmf"), "w")
        xdmf_phi.write_mesh(msh)

        xdmf_u = dolfinx.io.XDMFFile(msh.comm, os.path.join(
            paraview_solution_folder_name_xdmf, "u.xdmf"), "w")
        
        # Create directory only on rank 0
        if rank == 0:
            os.makedirs(paraview_solution_folder_name_xdmf, exist_ok=True)
        comm.Barrier()  # Wait for directory creation
        xdmf_phi = dolfinx.io.XDMFFile(msh.comm, os.path.join(
            paraview_solution_folder_name_xdmf, "phi.xdmf"), "w")
        xdmf_phi.write_mesh(msh)
        
        xdmf_u = dolfinx.io.XDMFFile(msh.comm, os.path.join(
            paraview_solution_folder_name_xdmf, "u.xdmf"), "w")

    if Data.save_solution_vtu:
        paraview_solution_folder_name_vtu = os.path.join(
            result_folder_name, "paraview-solutions_vtu")
        # Create directory only on rank 0
        if rank == 0:
            os.makedirs(paraview_solution_folder_name_vtu, exist_ok=True)
        
        comm.Barrier()  # Wait for directory creation
        
        vtk_sol = dolfinx.io.VTKFile(msh.comm, os.path.join(
            paraview_solution_folder_name_vtu, "phasefieldx.pvd"), "w")

    if rank == 0 and logger:
        logger.info(f" S t a r t i n g    A n a l y s i s ")
        logger.info(f" ---------------------------------- ")
        logger.info(f" ---------------------------------- ")

    t = 0
    step = 0
    while t < final_time:
        if rank == 0 and logger:
            logger.info(
                f"\n\nSolution at (pseudo) time = {t}, dt = {dt}, Step = {step} ")
            logger.info(
                f"===========================================================================")

        if update_boundary_conditions is not None:
            bc_ux, bc_uy, bc_uz = update_boundary_conditions(bc_list_u, t)
        else:
            bc_ux, bc_uy, bc_uz = 0, 0, 0

        if update_loading is not None:
            T_ux, T_uy, T_uz = update_loading(T_list_u, t)

        # if Data.fatigue:
        #    delta_alpha = np.abs(alpha_c.x.array - alpha_n.x.array) * np.heaviside((alpha_c.x.array - alpha_n.x.array) / dt, 1)
        #    alpha_cum_bar_c.x.array[:] = alpha_cum_bar_n.x.array + delta_alpha
        #    Fatigue.x.array[:] = fatigue_degradation(alpha_cum_bar_c.x.array, Data)

        error_L2_phi = 1
        error_L2_u = 1
        stagger_iter = 0
        while (error_L2_phi > stagger_error_tol or error_L2_u > stagger_error_tol or stagger_iter <
               min_stagger_iter) and (stagger_iter < max_stagger_iter):
            stagger_iter += 1
            
            if rank == 0 and logger:
                logger.info(f" Stagger Iteration: {stagger_iter}")
                logger.info(f" ---------------------- ")

            # Displacement --------------------------------------------
            if rank == 0 and logger:
                logger.info(f">>> Solving phase for dofs: u ")
            problem_u.solve()
            converged = problem_u.solver.getConvergedReason()
            u_iterations = problem_u.solver.getIterationNumber()
            
            residuals = snes_u.getConvergenceHistory()
            residual_norm_u = snes_u.getFunctionNorm()
            error_L2_u = eval_error_L2_normalized(u_new, u_old, msh)

            if rank == 0 and logger:
                if converged <= 0:
                    logger.error(f"Solver did not converge, got {converged}.")
                    raise RuntimeError(f"Solver did not converge, got {converged}.")
                else:
                    logger.info(f" Newton iterations: {u_iterations}")
                    logger.info(f" Residual norm u: {residual_norm_u}")
                    logger.info(f" Converged reason {converged}.")
                    logger.info(f" Residual history u: {residuals}")
                    logger.info(f" L2 error in u   direction:  {error_L2_u}")

            u_old.x.array[:] = u_new.x.array

            #  Irreversibility ....
            if _H12Q == "dg0":  # 12Q:
                V_c.interpolate(_psi12Q)  # 12Q: psi_a tai tam o (DG0)
            elif _H12Q in ("nmax", "nmean"):  # 13T:
                _psi_nut13T()  # 13T:
            else:  # 12Q:
                project(psi_a(u_new, Data), V_c)

            if Data.irreversibility == "miehe":
                H.x.array[:] = np.maximum(V_c.x.array, V_n.x.array)
            else:
                H.x.array[:] = V_c.x.array

            if Data.fatigue:
                project(g(Φ_old, Data.degradation_function) * V_c, alpha_c)

                accelerated = False
                if accelerated:
                    N = 100
                    delta_alpha = N * alpha_c.x.array
                else:
                    delta_alpha = np.abs(alpha_c.x.array - alpha_n.x.array) * \
                        np.heaviside(
                            (alpha_c.x.array - alpha_n.x.array) / dt, 1)
                alpha_cum_bar_c.x.array[:] = alpha_cum_bar_n.x.array + delta_alpha
                Fatigue.x.array[:] = fatigue_degradation(
                    alpha_cum_bar_c.x.array, Data)

            # Phase-field ---------------------------------------------
            if rank == 0 and logger:
                logger.info(f">>> Solving phase for dofs: Φ ")
            problem_phi.solve()
            converged = problem_phi.solver.getConvergedReason()
            phi_iterations = problem_phi.solver.getIterationNumber()
        
            residuals = snes_phi.getConvergenceHistory()
            residual_norm_phi = snes_phi.getFunctionNorm()
            error_L2_phi = eval_error_L2_normalized(Φ_new, Φ_old, msh)
            if rank == 0 and logger:
                if converged <= 0:
                    logger.error(f"Solver did not converge, got {converged}.")
                    raise RuntimeError(f"Solver did not converge, got {converged}.")
                else:
                    logger.info(f" Newton iterations: {phi_iterations}")
                    logger.info(f" Residual norm Φ: {residual_norm_phi}")
                    logger.info(f" Converged reason {converged}.")
                    logger.info(f" Residual history Φ: {residuals}")
                    logger.info(f" L2 error in Φ direction:  {error_L2_phi}")

            Φ_old.x.array[:] = Φ_new.x.array

        # Irreversibility ....
        if Data.irreversibility == "miehe":
            V_n.x.array[:] = np.maximum(V_c.x.array, V_n.x.array)

        if Data.fatigue:
            # project(g(Φ_new, Data.degradation_function) * V_c, alpha_c)
            # delta_alpha = np.abs(alpha_c.x.array - alpha_n.x.array) * np.heaviside((alpha_c.x.array - alpha_n.x.array) / dt, 1)

            # alpha_cum_bar_c.x.array[:] = alpha_cum_bar_c.x.array + delta_alpha
            # + delta_alpha
            alpha_cum_bar_n.x.array[:] = alpha_cum_bar_c.x.array
            alpha_n.x.array[:] = alpha_c.x.array

        # Save results
        ######################################################################
        if rank == 0 and logger:
            logger.info(f"\n\n Saving results: ")

            # conv ---------------------------------------------------------------
            append_results_to_file(os.path.join(result_folder_name, "phasefieldx.conv"),
                                '#step\tstagger\titerPhi\titerU', step, stagger_iter, phi_iterations, u_iterations)

            # Degree of freedom --------------------------------------------------
            append_results_to_file(os.path.join(result_folder_name, "top.dof"),
                                '#step\tUx\tUy\tUz\tphi', step, bc_ux, bc_uy, bc_uz, 0.0)

        # Reaction -----------------------------------------------------------
        if comm.Get_size() == 1: # Only available for single process
            for i in range(0, len(bc_list_u)):
                R = calculate_reaction_forces(J_u_form, F_u_form, [bc_list_u[i]], u_new, V_u, msh.topology.dim)
                append_results_to_file(os.path.join(
                    result_folder_name, bcs_list_u_names[i] + ".reaction"), '#step\tRx\tRy\tRz', step, R[0], R[1], R[2])

        # 12Q: phan luc canh tren = cong ao noi voi w (w_y = 1 tai bac tu do cua bc ten "top"), chay duoc song song;
        # 12Q: ghi loaddisp_<OUT_TAG>.txt (u_top, F).  Khong doi phep giai.
        if os.environ.get("OUT_TAG"):  # 12Q:
            if step == 0 or "_w12Q" not in dir():  # 12Q:
                _w12Q = dolfinx.fem.Function(V_u)  # 12Q:
                _bt12Q = bc_list_u[bcs_list_u_names.index("top")]  # 12Q:
                _w12Q.x.array[_bt12Q.dof_indices()[0]] = 1.0  # 12Q:
                _w12Q.x.scatter_forward()  # 12Q:
                _Ff12Q = dolfinx.fem.form(ufl.replace(F_u, {δu: _w12Q}))  # 12Q:
            _Ft12Q = comm.allreduce(dolfinx.fem.assemble_scalar(_Ff12Q), op=MPI.SUM)  # 12Q:
            if rank == 0:  # 12Q:
                with open(f"loaddisp_{os.environ['OUT_TAG']}.txt", "a") as _f12Q:  # 12Q:
                    _f12Q.write(f"{bc_uy:.10e} {_Ft12Q:.10e}\n")  # 12Q:

        # Energy -------------------------------------------------------------
        E, PSI_a, PSI_b = compute_total_energies(u_new, Φ_new, Data, comm, dx=ufl.dx)
        gamma, gamma_phi, gamma_gradphi = calculate_crack_surface_energy(Φ_new, Data.l, comm, case, ufl.dx)

        if Data.fatigue:
            W_phi = comm.allreduce(dolfinx.fem.assemble_scalar(dolfinx.fem.form(
                Fatigue * Data.Gc * 1 / (2 * Data.l) * ufl.inner(Φ_new, Φ_new) * ufl.dx)),op=MPI.SUM)
            W_gradphi = comm.allreduce(dolfinx.fem.assemble_scalar(dolfinx.fem.form(
                Fatigue * Data.Gc * Data.l / 2 * ufl.inner(ufl.grad(Φ_new), ufl.grad(Φ_new)) * ufl.dx)),op=MPI.SUM)
            alpha_acum = comm.allreduce(dolfinx.fem.assemble_scalar(
                dolfinx.fem.form(alpha_cum_bar_c * ufl.dx)),op=MPI.SUM)
        else:
            W_phi = Data.Gc * gamma_phi
            W_gradphi = Data.Gc * gamma_gradphi
            alpha_acum = 0.0

        W = W_phi + W_gradphi

        EplusW = E + W

        # Only rank 0 writes energy results
        if rank == 0:
            header = '#step\tEplusW\tE\tW\tW_phi\tW_gradphi\tgamma\tgamma_phi\tgamma_gradphi\tPSI_a\tPSI_b\talpha_acum'
            append_results_to_file(os.path.join(result_folder_name, "total.energy"), header, step, EplusW,
                                E, W, W_phi, W_gradphi, gamma, gamma_phi, gamma_gradphi, PSI_a, PSI_b, alpha_acum)

        # Paraview -----------------------------------------------------------
        if Data.save_solution_xdmf:
            xdmf_phi.write_function(Φ_new, step)
            xdmf_u.write_function(u_new, step)

        if Data.save_solution_vtu:
            vtk_sol.write_function([Φ_new, u_new], step)

        _o12Q = os.environ.get("OUT_TAG")  # 12Q: ghi Phi cuoi (de do goc), moi buoc, ghi de
        if _o12Q:  # 12Q:
            with dolfinx.io.XDMFFile(msh.comm, f"damage_{_o12Q}.xdmf", "w") as _xf12Q:  # 12Q:
                _xf12Q.write_mesh(msh)  # 12Q:
                _xf12Q.write_function(Φ_new, t)  # 12Q:
            if rank == 0:  # 12Q:
                print(f"  12Q step {step}: stagger {stagger_iter}", flush=True)  # 12Q:

        t += dt
        step += 1

    if Data.save_solution_xdmf:
        xdmf_phi.close()
        xdmf_u.close()

    if Data.save_solution_vtu:
        vtk_sol.close()

    if rank == 0:
        end = time.perf_counter()
        if logger:
            log_end_analysis(logger, end - start)
