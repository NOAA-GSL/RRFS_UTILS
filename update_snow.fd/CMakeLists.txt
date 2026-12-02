list(APPEND src_update_snow
  module_mpas_cells.f90
  grib2_read_snow_mod.f90
  module_imssnow.f90
  update_snow_mpas.f90
  process_imssnow_mpas.f90)

add_executable(process_imssnow_mpas.exe ${src_update_snow})
target_link_libraries(process_imssnow_mpas.exe PRIVATE ${PROJECT_NAME}::ncio
                                                 PRIVATE NetCDF::NetCDF_Fortran
                                                 PRIVATE g2::g2_4
                                                 PRIVATE g2tmpl::g2tmpl
                                                 PRIVATE bacio::bacio_4
						 PRIVATE ip::ip_4
                                                 PRIVATE MPI::MPI_Fortran)

if(OpenMP_Fortran_FOUND)
  target_link_libraries(process_imssnow_mpas.exe PRIVATE OpenMP::OpenMP_Fortran)
endif()

add_executable(check_imssnow_mpas.exe check_imssnow_mpas.f90)
target_link_libraries(check_imssnow_mpas.exe PRIVATE ${PROJECT_NAME}::ncio
                                               PRIVATE NetCDF::NetCDF_Fortran
                                               PRIVATE g2::g2_4
                                               PRIVATE g2tmpl::g2tmpl
                                               PRIVATE bacio::bacio_4
					       PRIVATE ip::ip_4
                                               PRIVATE MPI::MPI_Fortran)

if(OpenMP_Fortran_FOUND)
  target_link_libraries(check_imssnow_mpas.exe PRIVATE OpenMP::OpenMP_Fortran)
endif()

install(
  TARGETS process_imssnow_mpas.exe check_imssnow_mpas.exe
  EXPORT ${PROJECT_NAME}Exports
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
