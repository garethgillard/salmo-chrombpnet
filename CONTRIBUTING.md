# Contributing to salmo-chrombpnet

salmo-chrombpnet belongs to the Norwegian University of Life Sciences (NMBU) and is maintained by Gareth Gillard. Its
code, like the released models and the scorer, is under the [PolyForm Noncommercial 1.0.0](LICENSE) licence. Anyone
may propose a change by pull request (from a fork).

## The agreement

Before your first pull request is merged, you accept the [Contributor License Agreement](CLA.md). You keep the
copyright in what you write; NMBU gets a permanent licence to use it and to license the project, with your work in
it, on any terms (including commercial licences). You accept it once, by writing this sentence in a comment on your
first pull request: `I have read the salmo-chrombpnet CLA and I accept it`. NMBU staff contributing as part of their
job, and the maintainer, don't need to.

- If your employer has rights in what you write (most employment contracts give them that), make sure it agrees
  before you accept, as the agreement asks you to confirm (CLA.md, section 4).

## How to contribute

- Read AGENTS.md: the plan, the rules, and which decisions are the maintainer's ("Biology decisions belong to G").
- Work on a branch and open a pull request against `main`.
- Never commit data: no BAMs, FASTQs, genotypes, model weights or score tables, and no breeder data, not even in
  tests or examples.
- Keep it small: plain bash and `sbatch` scripts, few files, readable over clever; ask before adding a dependency.
