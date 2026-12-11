# Example Project

A minimal Python project: a small library, a CLI, and tests.
This part is my line.
## Layout

```
src/example_project/   package (core.py: logic, cli.py: command line)
tests/                 pytest tests
pyproject.toml         packaging and pytest config
```

## Usage

```bash
pip install -e .
example-project greet Ada          # Hello, Ada!
echo "the cat the hat" | example-project count --top 2
```

## Tests

```bash
pip install pytest
pytest
```
