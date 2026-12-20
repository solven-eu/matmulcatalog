# Contributing

Two different things are called "contributing" here:

| You want to | Read |
|---|---|
| **Publish schemes**: have your results registered in the catalog and credited to you, once or as you keep producing them | [PUBLISHING_SCHEMES.md](PUBLISHING_SCHEMES.md): wiring your repository, the file layouts we read, the index file, licences, one-off schemes |
| **Work on this repository**: the import gate, the search engine, the website, the paper | this page |

Publishing schemes needs no change to this repository's code: one registry entry on our side,
then the 3-hourly sync follows your repository.

## Code

Pull requests are welcome. Read [CLAUDE.md](CLAUDE.md) for the project conventions: field
discipline, optimality labels, and a regression test for every silent bug. Contributions
are accepted under this repository's licences.

Before building, fetch the schemes, which live in a separate repository mounted as a git
submodule (without it the catalog is empty and lookup-based tests fail):

```bash
git submodule update --init
mvn test
```

A change to scheme files is a pull request on
[solven-eu/matmulcatalog_schemes](https://github.com/solven-eu/matmulcatalog_schemes)
([PUBLISHING_SCHEMES.md](PUBLISHING_SCHEMES.md), "Pull requests with scheme files").
