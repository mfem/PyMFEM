//
// Copyright (c) 2020-2026, Princeton Plasma Physics Laboratory, All rights reserved.
//
%module(package="mfem._par") mixed_system

%{
#include "mfem.hpp"
#include "numpy/arrayobject.h"
#include "../common/pyoperator.hpp"
#include "../common/pycoefficient.hpp"
#include "../common/pyintrules.hpp"
#include "../common/pybilininteg.hpp"
#include "../common/pynonlininteg.hpp"
%}

%include "../common/mfem_config.i"
%include "../common/existing_mfem_headers.i"
#ifdef FILE_EXISTS_FEM_MIXED_SYSTEM_MIXED_SYSTEM

%include mpi4py/mpi4py.i
%mpi4py_typemap(Comm, MPI_Comm);

%init %{
import_array1(-1);
%}

%include "exception.i"
%import "array.i"
%import "vector.i"
%import "blockvector.i"
%import "blockoperator.i"
%import "operators.i"
%import "handle.i"
%import "fespace.i"
%import "gridfunc.i"
%import "linearform.i"
%import "bilininteg.i"
%import "bilinearform.i"
%import "nonlinearform.i"
%import "hybridization.i"
%import "estimators.i"
%import "pfespace.i"
%import "pgridfunc.i"
%import "plinearform.i"
%import "pbilinearform.i"
%import "hypre.i"
%include "../common/exception.i"

%include "../common/mixed_system_ext.i"

namespace mfem {
%pythonappend ParMixedSystemForm::ParMixedSystemForm %{
    self._link = (fes_u, fes_p)
%}
}

%include "fem/mixed_system/mixed_system_reduction.hpp"
%include "fem/mixed_system/mixed_system_hybridization.hpp"
%include "fem/mixed_system/mixed_system_form.hpp"
%include "fem/mixed_system/pmixed_system_form.hpp"
%include "fem/mixed_system/bilininteg_hdg.hpp"
%include "fem/mixed_system/estimators_hdg.hpp"

MIXED_SYSTEM_FORM_TEMPLATES(mfem::SparseMatrix)
MIXED_SYSTEM_FORM_TEMPLATES(mfem::HypreParMatrix)

#endif // FILE_EXISTS_FEM_MIXED_SYSTEM_MIXED_SYSTEM
