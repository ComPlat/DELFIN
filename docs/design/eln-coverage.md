# What the ELN specialist can do in Chemotion

Routes read from the server's source, `ComPlat/chemotion_ELN@20e13f164b3b`
(`app/api/chemotion/*.rb`, 2026-12-21). All paths are below `/api/v1`. A
server of another version can lack a route; the probe finds out.

**Works**: a tool does it. Writes need one approval each and a probe capture.
**Works, not yet on a server**: the tool exists and ran against a fake only. A
write stays refused until the probe has captured it on the server.
**Possible**: the server has the route, no tool uses it yet.
**Closed**: the route exists and is kept shut on purpose.
**No route**: the API does not offer it.

## Everyday work

| A chemist wants to | State | Route |
|---|---|---|
| list collections, list what is in one | Works | `GET /collections`, `POST /search/samples`, `GET /research_plans` |
| open a sample, reaction, research plan, wellplate or screen | Works | `GET /samples/:id` and the same for the others |
| find a structure by SMILES or InChIKey | Works | `POST /search/samples` |
| create and change a sample | Works | `POST /samples`, `PUT /samples/:id` |
| set up a reaction, record conditions, times, yields | Works | `POST /reactions`, `PUT /reactions/:id` |
| write a research plan, add to its end | Works | `POST /research_plans`, `PUT /research_plans/:id` |
| add an analysis with files | Works | `POST /attachments/upload_chunk`, `PUT /containers/container` |
| make a collection, put elements in, move them | Works | `POST /collections`, `POST /collection_elements`, `DELETE /collection_elements/:id` |
| upload a finished lab run | Works | the create routes above |
| search by text, filters, substructure or similarity | Works, not yet on a server | `POST /search/all`, `POST /search/advanced`, `POST /search/structure` |
| read or download an attached file | Works, not yet on a server | `GET /attachments/:id` |
| download a whole dataset | Possible | `GET /attachments/zip/:container_id`, `GET /export_ds/dataset/:container_id` |
| change an analysis: name, text, status | Possible | `PUT /containers/container` |
| change or reorder blocks of a research plan | Works, not yet on a server | `PUT /research_plans/:id` |
| several entries in one request | Works, not yet on a server | the create routes, one after the other |
| split a sample into portions | Possible | `POST /samples/subsamples` |
| variations of a reaction | Works, not yet on a server | `PUT /reactions/:id` |
| add literature to an element | Works, not yet on a server | `GET /literatures`, `POST /literatures` |

## Other elements

| A chemist wants to | State | Route |
|---|---|---|
| create, change or fill a wellplate | Works, not yet on a server | `POST /wellplates`, `PUT /wellplates/:id` |
| fill a wellplate from a spreadsheet | Possible | `PUT /wellplates/import_spreadsheet/:id` |
| create or change a screen | Works, not yet on a server | `POST /screens`, `PUT /screens/:id` |
| cell lines | Works, not yet on a server | `GET /cell_lines`, `POST /cell_lines`, `PUT /cell_lines` |
| device descriptions | Works, not yet on a server | `GET /device_descriptions`, `POST /device_descriptions`, `PUT /device_descriptions/:id` |
| proteins and other macromolecules | Works, not yet on a server | `POST /sequence_based_macromolecule_samples`, `PUT /sequence_based_macromolecule_samples/:id` |
| mixtures: the components of a sample | Possible | `GET /components/:sample_id`, `PUT /components` |
| chemical inventory, safety data sheets | Possible | `GET /chemicals`, `POST /chemicals/create`, `PUT /chemicals` |
| vessels | Works, not yet on a server | `GET /vessels`, `POST /vessels/instances/create` |
| elements an administrator defined | Works, not yet on a server | served by the `labimotion` gem, not by this source tree |

## Around the entries

| A chemist wants to | State | Route |
|---|---|---|
| reports as a document, lists as a spreadsheet | Works, not yet on a server | `POST /reports`, `POST /reports/export_samples_from_selections` |
| export a research plan or a collection | Possible | `GET /research_plans/:id/export`, `POST /collections/export` |
| import a collection or a sample list | Possible | `POST /collections/import`, `POST /samples/import` |
| assign files from the inbox | Possible | `GET /inbox`, `POST /inbox/samples/:id` |
| private notes | Possible | `GET /private_notes`, `POST /private_notes` |
| labels on elements | Possible | `GET /user_labels/list_labels`, `POST /user_labels/bulk` |
| see earlier versions | Possible | `GET /versions/samples/:id` |
| calendar entries, weighing tasks | Possible | `POST /calendar_entries`, `POST /sample_tasks` |
| predict products | Possible | `POST /prediction/products` |

## Closed

| Action | State | Route |
|---|---|---|
| delete a sample, reaction or wellplate | Closed, decided: one approval per deletion, not built yet | `DELETE /samples/:id`, `DELETE /reactions/:id`, `DELETE /wellplates/:id` |
| delete a research plan, screen or cell line | Closed, as above; there is only the route that takes a selection | `DELETE /ui_state` |
| take a material out of a reaction | Closed, as above; the server destroys what the body leaves out | `PUT /reactions/:id` |
| delete an analysis, a file or a collection | Closed, as above | `DELETE /containers/:id`, `DELETE /attachments/:id`, `DELETE /collections/:id` |
| put back an earlier version | Closed; it replaces the present one | `POST /versions/revert` |
| share a collection or hand it over | Closed, not decided | `POST /collection_shares`, `POST /collection_shares/take_ownership/:id` |
| comments; on a shared element others can read them | Closed, not decided | `POST /comments` |
| accounts, groups, tokens, administration | Closed, not a chemist's entry | `POST /groups`, `POST /users/auth_token` |

## No route

* **Undelete.** A deleted element stays in the database, but no route brings
  it back. What was deleted is gone for everyone who uses the API or the
  notebook's pages.
* **Search in research plans.** `/search` serves samples, reactions,
  wellplates, screens, cell lines, macromolecules and device descriptions.
  Plans are listed per collection and read one by one.
