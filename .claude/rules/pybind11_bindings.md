If you create pybind11 bindings for c++ code, make sure to follow these guideline: 


- Follow the naming conventions used in the C++ code for consistency.
- If a binding is templated in C++, provide a factory function in python where the template parameters are passed as input arguments. 
- Ensure that the Python bindings have proper docstrings that describe the functionality and parameters, similar to the C++ documentation.
- To convert aare::NDView and aare::NDArray to python numpy array follow the aare conversion utilities provided in the aare library at python/src/np_helper.hpp
  - numpy arrays are taken as ``py::array_t<T>`` where ``T`` is the data type of the array elements. Dont add any other template arguments such as ``py::array::c_style``- They will be handled in the utility functions.They are converted to aare::NDView or aare::NDArray using the utilities provided in np_helper.hpp.
  - When returning aare::NDView or aare::NDArray to Python, convert them to ``py::array_t<T>`` create a raw pointer to the NDView, NDArray with new and pass it to the conversion utility ``return_image_data`` as defined in np_helper.hpp and return. 
  - for passed arrays always use ``noconvert()`` to avoid unnecessary copies and ensure the array is not converted implicitly by pybind11.
  - if the C++ object stores a view of a passed array, add ``py::keep_alive<1, N>()`` so that the array lives as long as the object (1 is ``self``, N the position of the array argument counting ``self`` as 1).
  - if the C++ object stores a reference of a passed object, also use ``py::keep_alive<1, N>()`` to ensure the referenced object lives as long as the C++ object.
