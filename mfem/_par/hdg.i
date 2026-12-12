%module(package="mfem._par") hdg
%{
#include <variant>
#include "mfem.hpp"
#include "numpy/arrayobject.h"
#include "../common/pyoperator.hpp"
#include "../common/pysolvers.hpp"
#include "../common/pycoefficient.hpp"
#include "../common/pyintrules.hpp"
#include "../common/pylininteg.hpp"
#include "../common/pybilininteg.hpp"
#include "../common/pynonlininteg.hpp"
#include "../common/io_stream.hpp"
using namespace mfem;
%}

%include "../common/mfem_config.i"
%include "../common/existing_mfem_headers.i"
#ifdef FILE_EXISTS_MINIAPPS_HDG_MIXED_SYSTEM_OP

%include mpi4py/mpi4py.i
%mpi4py_typemap(Comm, MPI_Comm);

%init %{
import_array1(-1);
%}

%include "exception.i"
%include "../common/exception.i"

%import "array.i"
%import "vector.i"
%import "blockvector.i"
%import "operators.i"
%import "coefficient.i"
%import "linearform.i"
%import "plinearform.i"
%import "mixed_system.i"

// compile the miniapp helper into the module (not part of libmfem)
%{
#include "miniapps/hdg/mixed_system_op.cpp"
%}

%include "../common/hdg_common.i"
HDG_FORMLIST_TYPEMAP(mfem::ParLinearForm)

%include "miniapps/hdg/mixed_system_op.hpp"

#endif
