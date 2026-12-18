# shinyssdtools (0.5.5)

* GitHub: <https://github.com/bcgov/shinyssdtools>
* Email: <mailto:seb@poissonconsulting.ca>

Run `revdepcheck::revdep_details(, "shinyssdtools")` for more info

## Newly broken

*   checking tests ...
     ```
       Running ‘testthat.R’
      ERROR
     Running the tests in ‘tests/testthat.R’ failed.
     Last 13 lines of output:
        19. │ │ │     └─shiny (local) contextFunc()
        20. │ │ │       └─shiny::..stacktraceon..(expr)
        21. │ │ ├─shiny::withReactiveDomain(...)
        22. │ │ │ └─promises::with_promise_domain(...)
        23. │ │ │   └─domain$wrapSync(expr)
        24. │ │ │     └─base::force(expr)
        25. │ │ └─withr::with_options(...)
        26. │ │   └─base::force(code)
        27. │ └─rlang::eval_tidy(quosure, mask, rlang::caller_env())
        28. └─testthat::expect_equal(...) at test-server-predict.R:346:7
       
       [ FAIL 1 | WARN 0 | SKIP 24 | PASS 186 ]
       Error:
       ! Test failures.
       Execution halted
     ```

