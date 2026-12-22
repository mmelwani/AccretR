# AccretR

AccretR builds icy moons and planets particle by particle and reports their bulk composition. All of the code is in `AccretR.R`, a script that users `source()`. Usage is in `README.md`.

## Commands

- Run the tests: `Rscript tests/testthat.R`
- Install R and the packages on Ubuntu: see `.github/workflows/tests.yml`

## How changes are made

Every change is reviewed by someone who did not write it, and Mohit merges.

1. **Task note.** Before any code, write the equation, its source, units, limits and expected test result in `notes/`.
2. **Independent check.** The reviewer works out the expected numbers from the paper before reading the code.
3. **Pull request.** One physics change each. Refactoring never shares a pull request with a change in results.
4. **Review.** The reviewer reruns the tests, tries to break the change, and repeats until a full pass finds nothing new.
5. **Sign-off.** Mohit approves the input data (Stage 2), the energy balance equation (Stage 4) and any claim about Europa (Stage 6).

## Rules

- No tuned constant without a source.
- Report a failed test. Never loosen it.
- Every check shows the command and its output. Do not write "verified" without them.
- State each formula's published range, and make the code warn outside it.
- Removing any source of uncertainty needs Mohit's approval.
- After finding an error, keep reviewing until a complete pass is clean.
- Keep one short note per task and one summary per stage in `notes/`.
- Write commit messages, pull request titles and descriptions, and merge messages impersonally: no "I", "we", "you" or "your". For example, "The registry is restored after a run", not "I restored your registry".
- Development discussions stay private. Commits, pull requests and files do not say who requested a change, and do not link to or mention internal plans, projects, chats, threads or sessions. Leave out the "Requested by" and "Claude-Session" lines.

## Reference results

`tests/testthat/reference/v2.0.0.csv` records what v2.0.0 computed, including results known to be wrong, such as the temperatures. A failing reference test means a result changed. If a pull request changes a result on purpose, it says which quantities changed and why, and drops only those from the comparison. Never regenerate the file from newer code.
