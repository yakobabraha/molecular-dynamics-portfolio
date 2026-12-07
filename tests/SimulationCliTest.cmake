set(config [=[
<MolSimConfig xmlns="http://tum.de/molsim"
              xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance"
              xsi:schemaLocation="http://tum.de/molsim MolSimConfig.xsd">
  <SimulationParameters>
    <StartTime>@start@</StartTime><EndTime>@end@</EndTime><DeltaT>1</DeltaT>
    <NoOutput>@no_output@</NoOutput>
    @thermostat@
  </SimulationParameters>
  <Cuboids><Cuboid>
    <X>5</X><Y>2</Y><Z>2</Z><N1>1</N1><N2>1</N2><N3>1</N3>
    <H>1</H><M>1</M><Vx>0.25</Vx><Vy>0</Vy><Vz>0</Vz>
    <ThermalVel>0</ThermalVel><Sigma>1</Sigma><Epsilon>1</Epsilon><Type>0</Type>
  </Cuboid></Cuboids>
  <DomainSize><X>20</X><Y>4</Y><Z>2.5</Z></DomainSize>
  <CutoffRadius>3</CutoffRadius>
  <BoundaryConditions>
    <BoundaryCondition><Direction>left</Direction><Type>outflow</Type></BoundaryCondition>
    <BoundaryCondition><Direction>right</Direction><Type>outflow</Type></BoundaryCondition>
    <BoundaryCondition><Direction>bottom</Direction><Type>outflow</Type></BoundaryCondition>
    <BoundaryCondition><Direction>top</Direction><Type>outflow</Type></BoundaryCondition>
  </BoundaryConditions>
</MolSimConfig>
]=])

function(run_molsim directory input)
    file(MAKE_DIRECTORY "${directory}")
    file(COPY "${SCHEMA}" DESTINATION "${directory}")
    file(GLOB output "${directory}/MD_vtk_*.vtu" "${directory}/Checkpoint_*.xml")
    if(output)
        file(REMOVE ${output})
    endif()
    execute_process(COMMAND "${CMAKE_COMMAND}" -E env OMP_NUM_THREADS=2 "${PROGRAM}" "${input}" ${ARGN}
        WORKING_DIRECTORY "${directory}" RESULT_VARIABLE status OUTPUT_VARIABLE log ERROR_VARIABLE errors
        TIMEOUT 20)
    if(NOT status STREQUAL "0")
        message(FATAL_ERROR "${input} exited with ${status}\n${log}\n${errors}")
    endif()
endfunction()

function(run_case name start end no_output thermostat)
    set(directory "${CASE_ROOT}/${name}")
    string(CONFIGURE "${config}" xml @ONLY)
    file(MAKE_DIRECTORY "${directory}")
    file(WRITE "${directory}/simulation.xml" "${xml}")
    run_molsim("${directory}" simulation.xml ${ARGN})
endfunction()

function(check_position name)
    file(READ "${CASE_ROOT}/${name}/MD_vtk_0030.vtu" vtk)
    if(NOT vtk MATCHES "<Points>[ \t\r\n]*<DataArray[^>]*>[ \t\r\n]*5[.]25[ \t\r\n]+2[ \t\r\n]+2[ \t\r\n]*</DataArray>")
        message(FATAL_ERROR "${name} should leave the particle at (5.25, 2, 2)")
    endif()
endfunction()

run_case(thermostat 0 30 false "<Thermostat><Nthermostat>1</Nthermostat><Target>0</Target></Thermostat>")
check_position(thermostat)
run_case(start_time 29 30 false "")
check_position(start_time)
run_case(xml_no_output 9970 10020 true "")
run_case(cli_no_output 9970 10020 false "" --no-output)
file(GLOB disabled_output "${CASE_ROOT}/xml_no_output/*.vtu" "${CASE_ROOT}/xml_no_output/Checkpoint_*.xml"
                         "${CASE_ROOT}/cli_no_output/*.vtu" "${CASE_ROOT}/cli_no_output/Checkpoint_*.xml")
if(disabled_output)
    message(FATAL_ERROR "Benchmark mode generated output: ${disabled_output}")
endif()

run_case(checkpoint 9999 10020 false "")
set(checkpoint "${CASE_ROOT}/checkpoint/Checkpoint_10000.xml")
file(READ "${checkpoint}" checkpoint_xml)
if(NOT checkpoint_xml MATCHES "<StartTime>10000</StartTime>")
    message(FATAL_ERROR "Checkpoint should contain the time after the completed step")
endif()
run_molsim("${CASE_ROOT}/resumed" "${checkpoint}")
file(SHA256 "${CASE_ROOT}/checkpoint/MD_vtk_10020.vtu" uninterrupted)
file(SHA256 "${CASE_ROOT}/resumed/MD_vtk_10020.vtu" resumed)
if(NOT uninterrupted STREQUAL resumed)
    message(FATAL_ERROR "Checkpoint resume should reproduce the uninterrupted simulation frame")
endif()
