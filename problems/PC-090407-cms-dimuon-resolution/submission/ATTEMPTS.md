# Test attempts for PC-90407

All three new tables were trained and scored on validation before looking at held-out results. The choice of gain 3 for the main table preceded every new test evaluation. No parameters were changed on the basis of test results. Training used the 35 runs in the manifest. Development, comparisons and hyperparameter selection used the 11 validation runs.

| Frozen model | SHA-256 of correction JSON | Validation S in GeV | Test use |
| --- | --- | ---: | --- |
| Main, gain 3 | 1f46ca8b2edfa2a666e7f71af840c6cc37bc2f53b70e63d005667552f239a25b | 1.175591 | official checker first, then audit |
| Geometry with constant scale, gain 0 | 988b4c4c79e860f0b184469f07dc84fa402d5246731652dcbfb47be1dad3dd28 | 1.199110 | audit, then checker |
| Unit gain | 999b12d59dc219894cfdffd74bcaac392c137c8a04a6db8901de3e24dcfdeee5 | 1.186089 | audit, then checker |

The checker and audit also evaluate the pinned pilot, Rochester and published-coefficient GeoFit tables. The audit includes raw momenta as a diagnostic. Replays use the same functions. There were no further test candidates. Development-only variants included rescaling the pilot, changing impact-parameter cuts, adding uncertainty interactions, varying the robust loss and fitting a momentum-dependent curve directly to mass residuals. Some of the latter missed the validation mass targets. The retained spectrum term comes from a smoothed inclusive training histogram. Its strength and shape were chosen on validation. It is specific to the sample and can change the response to a real momentum shift.

The three checker logs are level 0. No evaluator reproduction or record is claimed.
