//
// Copyright (c) 2020-2026, Princeton Plasma Physics Laboratory, All rights reserved.
//
/*
   coefficient.i
   SWIG interface file for coefficient.hpp

   Features
   1) function callback for VectorFunctionCoefficent


   Date: 2016. 2. 18
   Author: S. Shiraiwa (MIT)
 */
%module(package="mfem._ser", directors="1")  coefficient
%feature("autodoc", "1");
/*%module  coefficient*/
%{
#include <iostream>
#include <sstream>
#include <fstream>
#include <limits>
#include <cmath>
#include <cstring>
#include <ctime>
#include "mfem.hpp"
#include "numpy/arrayobject.h"
#include "../common/pyoperator.hpp"
#include "../common/pycoefficient.hpp"
#include "../common/pyintrules.hpp"
#include "../common/pybilininteg.hpp"
%}

// initialization required to return numpy array from SWIG
%init %{
import_array1(-1);
%}

%include "exception.i"

%import "globals.i"
%import "array.i"
%import "matrix.i"
%import "symmat.i"
%import "intrules.i"
%import "sparsemat.i"
%import "densemat.i"
%import "vector.i"
%import "eltrans.i"
%import "../common/exception_director.i"

%ignore Function;

namespace mfem {
%pythonprepend MatrixConstantCoefficient::MatrixConstantCoefficient(const DenseMatrix &m) %{
   try:
      import numpy as np
      value = np.asarray(m, dtype=float)
      can_np_array = True
   except:
      can_np_array = False

   if can_np_array:
      v = mfem._ser.vector.Vector(np.transpose(value).flatten())
      m = mfem._ser.densemat.DenseMatrix(v.GetData(), value.shape[0], value.shape[1])
      self._value = (v,m)
   else:
      pass
%}
%pythonprepend VectorConstantCoefficient::VectorConstantCoefficient(const Vector &v) %{
   try:
      import numpy as np
      value = np.asarray(v, dtype=float).flatten()
      can_np_array = True
   except:
      can_np_array = False

   if can_np_array:
      v = mfem._ser.vector.Vector(value)
      self._value = v
   else:
      pass
%}
}
%include "../common/coefficient_common.i"

%feature("notabstract") mfem::VectorFunctionCoefficient;
%feature("notabstract") mfem::VectorConstantCoefficient;
%feature("notabstract") mfem::VectorDeltaCoefficient;
%feature("notabstract") mfem::MatrixArrayCoefficient;
%feature("notabstract") mfem::MatrixFunctionCoefficient;
%feature("notabstract") mfem::MatrixConstantCoefficient;
%feature("notabstract") mfem::CurlGridFunctionCoefficient;
%feature("notabstract") mfem::SymmetricMatrixConstantCoefficient;
%feature("notabstract") mfem::SymmetricMatrixFunctionCoefficient;
%feature("notabstract") mfem::VectorQuadratureFunctionCoefficient;

/*
%exception {
    try { $action }
    catch (Swig::DirectorException &e) { SWIG_fail; }
    //catch (...){
    //  SWIG_fail;
    //}
    //    catch (Swig::DirectorMethodException &e) { SWIG_fail; }
    //    catch (std::exception &e) { SWIG_fail; }
}
%feature("director:except") {
    if ($error != NULL) {
        throw Swig::DirectorMethodException();
    }
}
*/
%include "../common/typemap_macros.i"
LIST_TO_MFEMOBJ_POINTERARRAY_IN(mfem::IntegrationRule const *irs[],  mfem::IntegrationRule *, 0)
LIST_TO_MFEMOBJ_ARRAY_IN(const mfem::Array<mfem::Coefficient*> & coefs,  mfem::Coefficient *)
LIST_TO_MFEMOBJ_ARRAY_IN(const mfem::Array<mfem::VectorCoefficient*> & coefs,  mfem::VectorCoefficient *)
LIST_TO_MFEMOBJ_ARRAY_IN(const mfem::Array<mfem::MatrixCoefficient*> & coefs,  mfem::MatrixCoefficient *)

/* define CoefficientPtrArray, VectorCoefficientPtrArray, MatrixCoefficientPtrArray */
%import "../common/array_listtuple_typemap.i"
ARRAY_LISTTUPLE_INPUT_SWIGOBJ(mfem::Coefficient *, 1)
ARRAY_LISTTUPLE_INPUT_SWIGOBJ(mfem::VectorCoefficient *, 1)
ARRAY_LISTTUPLE_INPUT_SWIGOBJ(mfem::MatrixCoefficient *, 1)  
  
%import "../common/array_instantiation_macro.i"
IGNORE_ARRAY_METHODS(mfem::Coefficient *)
INSTANTIATE_ARRAY0(Coefficient *, Coefficient, 1)
IGNORE_ARRAY_METHODS(mfem::VectorCoefficient *)
INSTANTIATE_ARRAY0(VectorCoefficient *, VectorCoefficient, 1)
IGNORE_ARRAY_METHODS(mfem::MatrixCoefficient *)
INSTANTIATE_ARRAY0(MatrixCoefficient *, MatrixCoefficient, 1)

namespace mfem { class CoefficientVector; }

%include "fem/coefficient.hpp"
%include "../common/numba_coefficient.i"

%feature("director") mfem::VectorPyCoefficientBase;
%feature("director") mfem::PyCoefficientBase;
%feature("director") mfem::MatrixPyCoefficientBase;
// Only the evaluation callbacks are meant to be overridden in Python. Directors
// for the inherited virtual Project()/GetCoefficientSize()/EvalSymmetric() would
// call back to Python, which dispatches virtually to the director again
// (infinite recursion, e.g. Project(CoefficientVector&) with partial assembly).
%feature("nodirector") mfem::PyCoefficientBase::Project;
%feature("nodirector") mfem::PyCoefficientBase::GetCoefficientSize;
%feature("nodirector") mfem::VectorPyCoefficientBase::Project;
%feature("nodirector") mfem::VectorPyCoefficientBase::GetCoefficientSize;
%feature("nodirector") mfem::MatrixPyCoefficientBase::Project;
%feature("nodirector") mfem::MatrixPyCoefficientBase::GetCoefficientSize;
%feature("nodirector") mfem::MatrixPyCoefficientBase::EvalSymmetric;

%inline %{
/* these fakes are only for define the function signature */
double fake_func(const mfem::Vector &x)
{
  return 0.0;
}
void fake_func_vec(const mfem::Vector &x, mfem::Vector &Ht)
{
     Ht(0) = 0.0;
     Ht(1) = 0.0;
     Ht(2) = 0.0;
}

void fake_func_mat(const mfem::Vector &x, mfem::DenseMatrix &Kt)
{
  Kt(0,0) = 1.0;
  Kt(1,0) = 0.0;
  Kt(2,0) = 0.0;
  Kt(0,1) = 0.0;
  Kt(1,1) = 1.0;
  Kt(2,1) = 0.0;
  Kt(0,2) = 0.0;
  Kt(1,2) = 0.0;
  Kt(2,2) = 1.0;
}
namespace mfem{
double PyCoefficientBase::Eval(ElementTransformation &T,
                               const IntegrationPoint &ip)
{
   double x[3];
   Vector transip(x, 3);

   T.Transform(ip, transip);

   if (isTimeDependent)
   {
     return _EvalPyT(transip, GetTime());
   }
   else
   {
     return _EvalPy(transip);
   }
}
void VectorPyCoefficientBase::Eval(Vector &V, ElementTransformation &T,
                                     const IntegrationPoint &ip)
{
   double x[3];
   Vector transip(x, 3);

   T.Transform(ip, transip);

   V.SetSize(vdim);
   if (isTimeDependent)
   {
      _EvalPyT(transip, GetTime(),  V);
   }
   else
   {
      _EvalPy(transip, V);
   }
}

void VectorPyCoefficientBase::Eval(DenseMatrix &M, ElementTransformation &T,
                                  const IntegrationRule &ir)

{
   Vector Mi;
   M.SetSize(vdim, ir.GetNPoints());
   for (int i = 0; i < ir.GetNPoints(); i++)
   {
      M.GetColumnReference(i, Mi);
      const IntegrationPoint &ip = ir.IntPoint(i);
      T.SetIntPoint(&ip);
      Eval(Mi, T, ip);
   }
}

void MatrixPyCoefficientBase::Eval(DenseMatrix &K, ElementTransformation &T,
                                     const IntegrationPoint &ip)
{
   double x[3];
   Vector transip(x, 3);

   T.Transform(ip, transip);
   K.SetSize(height, width);
   if (isTimeDependent)
   {
      _EvalPyT(transip, GetTime(),  K);
   }
   else
   {
      _EvalPy(transip, K);
   }
}

}  /* end of name space*/
%}
%include "../common/pycoefficient.hpp"

%include "../common/pycoefficient.i"

