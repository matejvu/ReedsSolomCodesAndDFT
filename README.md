## Compiling
tasks.json contains execution for the compalation, in vscode just use Ctrl+Shift+B
In order to compile for main.c add it instead of benchmark.c in tasks.json as the last argument.

## Running
When running you will always use executable.exe but depending on comiling it can run different things:
    main.c is the only thing that you should compile in order to check if the implementations work
    benchmark.c is what should you compile to get the benchmark results when running

## Content
utils - functions used for matrix computation (printing, gaussian elimination, etc.) <br />
encoding - functions required by the *Task 1* <br />
welch_berlekamp - implementaions from *Task 3* as well as the *Task 4.3* <br />
fft - implementation of direct and inverse DFT for task *Task 4.2* <br />
benchmark - code that runs the benchmarks <br />
