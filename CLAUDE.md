# AccretR

AccretR builds icy moons and planets particle by particle and reports their bulk composition. All of the code is in `AccretR.R`, a script that users `source()`. It reads the material compositions from `AccretR_materials.csv`. Usage is in `README.md`.

## Commands

- Run the tests: `Rscript tests/testthat.R`
- Install R and the packages on Ubuntu: see `.github/workflows/tests.yml`

## How changes are made

Every change is reviewed by someone who did not write it, and Mohit merges.

1. **Task note.** Before any code, write the equation, its source, units, limits and expected test result in `notes/`.
2. **Independent check.** The reviewer works out the expected numbers from the paper before reading the code.
3. **Pull request.** One physics change each. Refactoring never shares a pull request with a change in results.
4. **Review.** The reviewer reruns the tests, tries to break the change, and repeats until a full pass finds nothing new.
5. **Sign-off.** Mohit approves the input data, the surface energy balance equation and any claim about Europa.

## Rules

- No tuned constant without a source.
- Report a failed test. Never loosen it.
- Every check shows the command and its output. Do not write "verified" without them.
- State each formula's published range, and make the code warn outside it.
- Removing any source of uncertainty needs Mohit's approval.
- After finding an error, keep reviewing until a complete pass is clean.
- Keep one short note per task in `notes/`.
- Development discussions stay private. Commits, pull requests and files do not say who requested a change, and do not link to or mention internal plans, projects, chats, threads or sessions. Leave out the "Requested by" and "Claude-Session" lines.

## Writing

These rules apply to commit messages, pull requests, the README, user guides, notes, code comments and error messages. Bullet points and tables are fine.

- Write commit messages, pull request titles and descriptions, and merge messages impersonally, without "I", "we", "you" or "your". Example: "The registry is restored after a run."
- Do not use em dashes or semicolons in prose. Use a colon only before a list or an example.
- Use American spelling, plain words and the active voice.
- State the result first, then the method if the reader needs it.
- Give numbers and names where they exist, such as "seven runs" or "`foreach` backend".
- Delete sentences about the text itself, such as "It is worth noting that", and short sentences that only repeat the previous one.
- Keep connectives such as "because", "so" and "however". A series of unconnected short sentences reads as a list of facts.
- Avoid repeated "not X but Y", "X rather than Y", groups of three, and clauses with identical structure.
- Avoid metaphors, idioms and dramatic phrasing, in headings too. A heading names its content.
- Avoid stock words such as "robust", "leverage", "delve", "crucial", "landscape", "utilize" and "characterize". Do not use "hold", "carry" or "directly" as filler.
- Define labels invented during the work, or replace them with plain words.
- Cite the primary source for a claim, and confirm that it states the claim. Mark anything unconfirmed, and never cite unpublished work.
- Before committing, search the text for these patterns and read it once as a new user.

## Reference results

`tests/testthat/reference/v2.0.0.csv` records what v2.0.0 computed, including results known to be wrong, such as the temperatures. A failing reference test means a result changed. If a pull request changes a result on purpose, it says which quantities changed and why, and drops only those from the comparison. Never regenerate the file from newer code.
