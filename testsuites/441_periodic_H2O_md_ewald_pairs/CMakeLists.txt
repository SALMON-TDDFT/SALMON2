# Several runs in one test: launcher.py keeps the exit status of each run.
get_filename_component(TEST_NAME ${CMAKE_CURRENT_LIST_DIR} NAME)

file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/launcher.py  DESTINATION ${CMAKE_CURRENT_BINARY_DIR} FILE_PERMISSIONS OWNER_EXECUTE OWNER_READ OWNER_WRITE)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/verification DESTINATION ${CMAKE_CURRENT_BINARY_DIR} FILE_PERMISSIONS OWNER_EXECUTE OWNER_READ OWNER_WRITE)

add_test(NAME "run_${TEST_NAME}"    COMMAND ./launcher.py "${TEST_COMMAND}")
add_test(NAME "verify_${TEST_NAME}" COMMAND ./verification)

set_tests_properties("run_${TEST_NAME}"    PROPERTIES RUN_SERIAL ENABLE)
set_tests_properties("run_${TEST_NAME}"    PROPERTIES FIXTURES_SETUP "run_${TEST_NAME}")
set_tests_properties("verify_${TEST_NAME}" PROPERTIES FIXTURES_REQUIRED "run_${TEST_NAME}")
