from example_project import greet, word_count
from example_project.cli import main


def test_greet_default():
    assert greet() == "Hello, world!"


def test_greet_name():
    assert greet("Ada") == "Hello, Ada!"
    assert greet("   ") == "Hello, world!"


def test_word_count():
    assert word_count("The cat, the hat!") == {"the": 2, "cat": 1, "hat": 1}
    assert word_count("") == {}


def test_cli_greet(capsys):
    assert main(["greet", "Bob"]) == 0
    assert capsys.readouterr().out == "Hello, Bob!\n"
