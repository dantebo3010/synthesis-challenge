A submission pull request adds one new `submissions/<id>/` holding `circuit.txt` and `submission.json`
(and optionally `notes/<id>.md`), and changes nothing else. Replace every `<...>` placeholder below:
the prose check refuses a description that still carries one, and any path it cites must exist in
this repository, and it may name no private repository.

**Task:** `<task id>`

**Method:** <what you did, in a sentence or two>

**Local check:** `make preflight AUTHOR=<your-github-login>` passed, and the verifier reports
T-count <n>, T-depth <n>, ancillas <n>.

**AI assistance:** <none, or the model and tool, also recorded in provenance.agent_model and provenance.agent_harness>
