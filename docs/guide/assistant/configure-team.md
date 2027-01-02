title: Configure an agent team
category: Team

Use a team when a design question would benefit from a geometry review and an independent modeling plan.

1. In the Assistant, choose the **Agent** and **Model** for the lead. Turn on **Team** with the group icon beside the approval mode, then open **Team settings**.
2. Configure the two roles. The **Geometry reviewer** identifies constraints and proposes checks. The **Modeling planner** identifies drivers and construction dependencies.
3. Leave **Same as lead** selected to reuse the lead's settings, or choose a different agent, model, and supported effort for a role. Choose **Save team**.
4. Describe the task and include any dimensions the reviewers need in this message. Expand **Details** to check each review. The lead checks the proposals against the live model and carries out approved changes.

For a first review, try “Check a 20 × 40 × 5 mm plate made from two 10 × 40 × 5 mm volumes joined along the 40 × 5 mm faces. Propose matching face counts for a 2.5 mm target size. Report the expected count before meshing.” With 4 × 16 × 2 cells per block, expect 256 hexes. A conforming mesh shares the 17 × 3 interface nodes, leaving 459 distinct nodes.

## What reviewers receive

Studio sends each reviewer your current message and its role instructions. Keep private details out of the message. Studio reserves chat history, attachments, selection data and live tools for the lead.

Reviewers can work in parallel. When both use Ollama, Studio runs them one at a time to limit memory use. For planning or delegation built into the selected agent, leave **Team** off and ask that agent directly.

Studio remembers your reviewer choices. Check the recipients and turn **Team** on again after starting or reopening a chat or switching providers. See [Where Assistant data goes](project-data.html) and [Agent roles and skills](roles-and-skills.html).
