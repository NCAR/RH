/* Positive control of ctest librh_no_globals (Q-129): a writable global, which the check must find
   and name. Not part of the library; built as an archive only for librh_no_globals_control. */
int controlCounter;
int controlTable[4] = {1, 2, 3, 4};
