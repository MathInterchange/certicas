# Integer factorization in TypeScript

To try the browser demo, run this command in this directory and open the [local demo](http://localhost:8000/demo.html).

```sh
python3 -m http.server 8000 --bind 127.0.0.1
```

Enter a positive integer and select **Factor**. The demo runs the bundled JavaScript in a Web Worker. Select **Stop** to cancel a calculation. The WebGPU option uses the browser’s compute adapter for the sieve when available.

To verify the 13 test inputs or compare CPU and WebGPU on semiprimes of 30 to 60 digits, follow the [test instructions](TESTING.md). The verifier checks the exact product and a recursive Lucas primality certificate for each prime factor in the corpus. For arbitrary inputs, the API reports probable primes and unresolved cofactors separately.

The [algorithm notes](ALGORITHM.md) describe the elliptic curve method, the quadratic sieve and the original benchmark runs.
