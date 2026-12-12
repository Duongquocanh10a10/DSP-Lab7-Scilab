// =========================================================================
// Lab 7 - Master Runner Script
// Executes all Lab 7 Scilab verification & simulation scripts cleanly
// =========================================================================

base_dir = "c:/Users/QUOC ANH PC/Downloads/Lab 7/scilab/";

scripts = [
    "ex1_to_ex4_verify.sce";
    "ex5_dft_sine.sce";
    "ex6_circular_conv.sce";
    "ex7_linear_conv.sce";
    "ex8_conv_methods.sce"
];

function run_one(p)
    exec(p, -1);
endfunction

for i = 1:size(scripts, "r")
    mprintf("\n>>> Running %s ...\n", scripts(i));
    run_one(base_dir + scripts(i));
end

mprintf("\n============================================================\n");
mprintf("ALL LAB 7 SCILAB SCRIPTS COMPLETED SUCCESSFULLY!\n");
mprintf("============================================================\n");
exit(0);
