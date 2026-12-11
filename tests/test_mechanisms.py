import unittest

from core.explainer import get_explanation
from core.quiz import load_questions, score_answer
from core.reaction_classifier import classify_groups


class MechanismTests(unittest.TestCase):
    def test_sample_reactions_from_the_readme(self):
        cases = [
            (("alkyl halide",), ("alkene",), (), "E2 Elimination Reaction"),
            (("alkyl halide",), ("alcohol",), ("H2O",), "SN1 Substitution Reaction"),
            (("alkyl halide",), ("alcohol",), ("KOH",), "SN2 Substitution Reaction"),
            (("alcohol",), ("alkene",), (), "E1 Dehydration"),
            (("amide",), ("amine",), (), "Hoffmann Rearrangement"),
        ]
        for reactants_fg, products_fg, names, expected in cases:
            self.assertEqual(classify_groups(reactants_fg, products_fg, names), expected)

    def test_hoffmann_has_an_eli15_explanation(self):
        text = get_explanation("Hoffmann Rearrangement", simple=True)
        self.assertIsNotNone(text)
        self.assertIn("amine", text.lower())

    def test_quiz_grades_a_label_and_loads_the_csv(self):
        self.assertTrue(score_answer(" sn2 ", "SN2"))
        self.assertFalse(score_answer("E1", "SN2"))
        questions = load_questions("data/jee_reactions.csv")
        self.assertGreaterEqual(len(questions), 4)
        self.assertIn("->", questions[0]["prompt"])


if __name__ == "__main__":
    unittest.main()
