//
//  Common SWIG directives for miniapps/hdg (MixedSystemOperator), shared by
//  the serial and parallel modules.
//

// std::vector<std::variant<Coefficient*,VectorCoefficient*>> <- list/tuple of
// Coefficient / VectorCoefficient objects (None entries are skipped)
%typemap(in) std::vector<std::variant<mfem::Coefficient*,mfem::VectorCoefficient*>>
  (std::vector<std::variant<mfem::Coefficient*,mfem::VectorCoefficient*>> tmp)
{
  if (!PySequence_Check($input)) {
    SWIG_exception(SWIG_TypeError, "expected a list of Coefficient/VectorCoefficient");
  }
  Py_ssize_t n = PySequence_Size($input);
  for (Py_ssize_t i = 0; i < n; i++) {
    PyObject *o = PySequence_GetItem($input, i);
    void *p = 0;
    if (o == Py_None) { Py_DECREF(o); continue; }
    if (SWIG_IsOK(SWIG_ConvertPtr(o, &p, $descriptor(mfem::Coefficient *), 0))) {
      tmp.push_back((mfem::Coefficient*) p);
    } else if (SWIG_IsOK(SWIG_ConvertPtr(o, &p, $descriptor(mfem::VectorCoefficient *), 0))) {
      tmp.push_back((mfem::VectorCoefficient*) p);
    } else {
      Py_DECREF(o);
      SWIG_exception(SWIG_TypeError, "list items must be Coefficient or VectorCoefficient");
    }
    Py_DECREF(o);
  }
  $1 = tmp;
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_POINTER)
  std::vector<std::variant<mfem::Coefficient*,mfem::VectorCoefficient*>>
{
  $1 = PySequence_Check($input) ? 1 : 0;
}

// std::vector<LinearForm*> / std::vector<ParLinearForm*> <- list/tuple of
// forms (None allowed, e.g. for a missing trace form)
%define HDG_FORMLIST_TYPEMAP(TYPE)
%typemap(in) std::vector<TYPE*> (std::vector<TYPE*> tmp)
{
  if (!PySequence_Check($input)) {
    SWIG_exception(SWIG_TypeError, "expected a list of linear forms");
  }
  Py_ssize_t n = PySequence_Size($input);
  for (Py_ssize_t i = 0; i < n; i++) {
    PyObject *o = PySequence_GetItem($input, i);
    void *p = 0;
    if (o != Py_None &&
        !SWIG_IsOK(SWIG_ConvertPtr(o, &p, $descriptor(TYPE *), 0))) {
      Py_DECREF(o);
      SWIG_exception(SWIG_TypeError, "list items must be linear forms or None");
    }
    tmp.push_back((TYPE*) p);
    Py_DECREF(o);
  }
  $1 = tmp;
}
%typemap(typecheck, precedence=SWIG_TYPECHECK_POINTER) std::vector<TYPE*>
{
  $1 = 0;
  if (PySequence_Check($input)) {
    $1 = 1;
    Py_ssize_t n = PySequence_Size($input);
    for (Py_ssize_t i = 0; i < n && $1; i++) {
      PyObject *o = PySequence_GetItem($input, i);
      void *p = 0;
      if (o != Py_None &&
          !SWIG_IsOK(SWIG_ConvertPtr(o, &p, $descriptor(TYPE *), SWIG_POINTER_NO_NULL))) {
        $1 = 0;
      }
      Py_DECREF(o);
    }
  }
}
%enddef

HDG_FORMLIST_TYPEMAP(mfem::LinearForm)

// keep Python objects referenced by the operator alive
%pythonappend mfem::hdg::MixedSystemOperator::MixedSystemOperator %{
    self._link = args
%}

%ignore mfem::hdg::MixedSystemOperator::GetMixedSystemForm;
%ignore mfem::hdg::MixedSystemOperator::GetParMixedSystemForm;

// ConstructOffsets returns Array<int> by value
%newobject mfem::hdg::MixedSystemOperator::ConstructOffsets;
